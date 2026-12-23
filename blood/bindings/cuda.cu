// CUDA transport for Blood's checkpointed PDHG. Build with nvcc. NCCL
// enables row-major multi-GPU grids without staging reductions on the CPU.
#include <cuda_runtime.h>
#ifdef JKOPT_NCCL
#include <nccl.h>
#endif
#include "accelerator.h"
#include "cuda_math.cuh"
#include <algorithm>
#include <memory>
#include <vector>

namespace {
struct RestoreDevice {
    int previous = -1;
    RestoreDevice() { cudaGetDevice(&previous); }
    ~RestoreDevice() { if (previous >= 0) cudaSetDevice(previous); }
};

template<class T>
__global__ void products(DeviceMatrix<T> a, const T *state, T *out, bool dual) {
    uint32_t j = blockIdx.x * blockDim.x + threadIdx.x;
    if (dual) {
        if (j < a.m) out[j] = tile_sum(a, a.n+j, state, true);
    } else if (j < a.n) {
        out[j] = tile_sum(a, j, state, false) - tile_sum(a, a.n+a.m+j, state, false);
    }
}

template<class T>
__global__ void project(uint32_t n, uint32_t m, const T *metric, const T *sum, T *state, bool dual) {
    uint32_t j = blockIdx.x * blockDim.x + threadIdx.x;
    if (dual && j < m) dual_step(n, j, metric, sum, state);
    if (!dual && j < n) primal_step(n, m, j, metric, sum, state);
}

template<class T>
bool allocate(T *&ptr, size_t count) {
    return cudaMalloc(reinterpret_cast<void **>(&ptr), sizeof(T)*std::max(count, size_t(1))) == cudaSuccess;
}
template<class T>
bool upload(T *&dst, const std::vector<T> &src) {
    return allocate(dst, src.size()) && (src.empty() ||
        cudaMemcpy(dst, src.data(), sizeof(T)*src.size(), cudaMemcpyHostToDevice) == cudaSuccess);
}

template<class T>
struct Card {
    cudaStream_t stream = nullptr;
    uint32_t *ptr = nullptr, *col = nullptr;
    T *val = nullptr, *metric = nullptr, *sum = nullptr, *state = nullptr;
    bool init(const JkPlan &p, uint64_t rank) {
        std::vector<uint32_t> offsets{0}, columns;
        std::vector<T> values;
        const auto row = rank/p.cols, col_id = rank%p.cols;
        for (uint64_t i = 0; i < 2*p.n+p.m; ++i) {
            for (uint64_t k = p.ptr[i]; k < p.ptr[i+1]; ++k) {
                if (p.rows*p.cols > 1) {
                    if (i >= p.n+p.m) return false;
                    uint64_t r = i < p.n ? p.col[k] : i-p.n;
                    uint64_t c = i < p.n ? i : p.col[k];
                    if (r*p.rows/p.m != row || c*p.cols/p.n != col_id) continue;
                }
                T v = static_cast<T>(p.val[k]);
                if (!std::isfinite(v) || (p.val[k] != 0 && v == 0)) return false;
                values.push_back(v);
                columns.push_back(static_cast<uint32_t>(p.col[k]));
            }
            offsets.push_back(static_cast<uint32_t>(values.size()));
        }
        return cudaSetDevice(static_cast<int>(rank)) == cudaSuccess &&
            cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) == cudaSuccess &&
            upload(ptr, offsets) && upload(col, columns) && upload(val, values) &&
            allocate(metric, 4*(p.n+p.m)) && allocate(sum, std::max(p.n, p.m)) && allocate(state, 2*p.n+p.m);
    }
};

struct Batch {
    virtual ~Batch() = default;
    virtual bool advance(uint64_t, const double *, double *) = 0;
};

template<class T>
struct Grid final : Batch {
    uint32_t n, m;
    std::vector<Card<T>> cards;
    std::vector<T> metric, point;
#ifdef JKOPT_NCCL
    std::vector<ncclComm_t> comm;
#endif
    Grid(const JkPlan &p) : n(p.n), m(p.m), cards(p.rows*p.cols),
        metric(4*(p.n+p.m)), point(2*p.n+p.m) {}
    ~Grid() override {
        RestoreDevice guard;
        for (size_t i = 0; i < cards.size(); ++i) {
            auto &c = cards[i];
            if (cudaSetDevice(static_cast<int>(i)) != cudaSuccess) continue;
#ifdef JKOPT_NCCL
            if (i < comm.size() && comm[i]) ncclCommDestroy(comm[i]);
#endif
            if (c.stream) cudaStreamDestroy(c.stream);
            cudaFree(c.ptr); cudaFree(c.col); cudaFree(c.val);
            cudaFree(c.metric); cudaFree(c.sum); cudaFree(c.state);
        }
    }
    bool init(const JkPlan &p) {
        for (size_t i = 0; i < cards.size(); ++i)
            if (!cards[i].init(p, i)) return false;
        if (cards.size() == 1) return true;
#ifdef JKOPT_NCCL
        comm.resize(cards.size());
        return ncclCommInitAll(comm.data(), static_cast<int>(comm.size()), nullptr) == ncclSuccess;
#else
        return false;
#endif
    }
    bool step(bool dual) {
        uint32_t size = dual ? m : n;
        if (!size) return true;
        uint32_t blocks = (size + 127) / 128;
        for (size_t i = 0; i < cards.size(); ++i) {
            if (cudaSetDevice(static_cast<int>(i)) != cudaSuccess) return false;
            auto &c = cards[i];
            DeviceMatrix<T> a{n, m, c.ptr, c.col, c.val};
            cudaLaunchConfig_t cfg{};
            cfg.gridDim = dim3(blocks);
            cfg.blockDim = dim3(128);
            cfg.stream = c.stream;
            if (cudaLaunchKernelEx(&cfg, products<T>, a, c.state, c.sum, dual) != cudaSuccess)
                return false;
        }
#ifdef JKOPT_NCCL
        if (cards.size() > 1) {
            if (ncclGroupStart() != ncclSuccess) return false;
            bool ok = true;
            for (size_t i = 0; i < cards.size(); ++i) {
                auto &c = cards[i];
                auto type = sizeof(T) == 4 ? ncclFloat32 : ncclFloat64;
                if (cudaSetDevice(static_cast<int>(i)) != cudaSuccess ||
                    ncclAllReduce(c.sum, c.sum, size, type, ncclSum, comm[i], c.stream) != ncclSuccess) {
                    ok = false;
                    break;
                }
            }
            if (ncclGroupEnd() != ncclSuccess || !ok) return false;
        }
#endif
        for (size_t i = 0; i < cards.size(); ++i) {
            if (cudaSetDevice(static_cast<int>(i)) != cudaSuccess) return false;
            auto &c = cards[i];
            cudaLaunchConfig_t cfg{};
            cfg.gridDim = dim3(blocks);
            cfg.blockDim = dim3(128);
            cfg.stream = c.stream;
            if (cudaLaunchKernelEx(&cfg, project<T>, n, m, c.metric, c.sum, c.state, dual) != cudaSuccess)
                return false;
            if (dual && cudaMemcpyAsync(c.state, c.state+n+m, sizeof(T)*n,
                    cudaMemcpyDeviceToDevice, c.stream) != cudaSuccess) return false;
        }
        return true;
    }
    bool advance(uint64_t count, const double *coeff, double *out) override {
        RestoreDevice guard;
        for (size_t k = 0; k < metric.size(); ++k) {
            metric[k] = static_cast<T>(coeff[k]);
            if ((!std::isfinite(metric[k]) && (k%4 >= 2 || std::isfinite(coeff[k]))) ||
                std::isnan(coeff[k]) || (k%4 == 3 && !metric[k])) return false;
        }
        for (size_t i = 0; i < cards.size(); ++i) {
            auto &c = cards[i];
            if (cudaSetDevice(static_cast<int>(i)) != cudaSuccess ||
                cudaMemcpyAsync(c.metric, metric.data(), sizeof(T)*metric.size(),
                    cudaMemcpyHostToDevice, c.stream) != cudaSuccess ||
                cudaMemsetAsync(c.state, 0, sizeof(T)*point.size(), c.stream) != cudaSuccess) return false;
        }
        for (uint64_t step_id = 0; step_id < count; ++step_id) {
            if (!step(false) || !step(true)) return false;
            if (!m && cudaMemcpyAsync(cards[0].state, cards[0].state+n, sizeof(T)*n,
                    cudaMemcpyDeviceToDevice, cards[0].stream) != cudaSuccess) return false;
        }
        for (size_t i = 0; i < cards.size(); ++i)
            if (cudaSetDevice(static_cast<int>(i)) != cudaSuccess ||
                cudaStreamSynchronize(cards[i].stream) != cudaSuccess) return false;
        if (cudaSetDevice(0) != cudaSuccess ||
            cudaMemcpy(point.data(), cards[0].state, point.size()*sizeof(T), cudaMemcpyDeviceToHost) != cudaSuccess)
            return false;
        std::copy(point.begin(), point.end(), out);
        return true;
    }
};
template<class T>
Batch *build(const JkPlan &p) {
    auto grid = std::make_unique<Grid<T>>(p);
    return grid->init(p) ? grid.release() : nullptr;
}
void *create(const JkPlan *p) {
    RestoreDevice guard;
    int count = 0;
    if (cudaGetDeviceCount(&count) != cudaSuccess || count < 1 ||
        p->rows > static_cast<uint64_t>(count)/p->cols || 2*p->n+p->m >= UINT32_MAX) return nullptr;
    try {
        return p->single ? build<float>(*p) : build<double>(*p);
    } catch (...) { return nullptr; }
}
void release(void *handle) { delete static_cast<Batch *>(handle); }
int32_t advance(void *handle, uint64_t count, const double *metric, double *state) {
    return static_cast<Batch *>(handle)->advance(count, metric, state);
}
}
extern "C" const JkDriver *jkopt_driver_v1(void) {
    static const JkDriver driver = {create, advance, release};
    return &driver;
}

namespace {
__global__ void flow_paths(const uint32_t *data, const uint32_t *starts,
                           uint32_t width, uint32_t *table) {
    constexpr uint32_t infinity = 1000000000;
    __shared__ uint32_t prior[128];
    const uint32_t s = threadIdx.x;
    prior[s] = s ? infinity : 0;
    __syncthreads();
    for (uint32_t i = starts[blockIdx.x]; i < starts[blockIdx.x + 1]; ++i) {
        const auto *stage = data + 6*i;
        const uint32_t need = stage[0] + s;
        uint32_t best = infinity;
        if (s <= stage[5]) {
            for (uint32_t k = 0; k < width && k <= need; ++k) {
                const uint32_t volume = need - k;
                if (volume > stage[1]) continue;
                const uint32_t cost = prior[k] + (volume ? stage[2] : 0) + volume*stage[3] + s*stage[4];
                if (cost < best) best = cost;
            }
        }
        __syncthreads();
        prior[s] = best;
        table[i*width+s] = best;
        __syncthreads();
    }
}

struct FlowBuffers {
    cudaStream_t stream = nullptr;
    uint32_t *data = nullptr, *starts = nullptr, *table = nullptr;
    ~FlowBuffers() {
        if (stream) cudaStreamSynchronize(stream);
        cudaFree(table);
        cudaFree(starts);
        cudaFree(data);
        if (stream) cudaStreamDestroy(stream);
    }
};
}

extern "C" int32_t jkopt_driver_flow_v1(const JkFlow *p) {
    RestoreDevice guard;
    FlowBuffers b;
    const size_t words = p->stages*6, offsets = p->paths+1, cells = p->stages*p->width;
    if (cudaSetDevice(0) != cudaSuccess ||
        cudaStreamCreateWithFlags(&b.stream, cudaStreamNonBlocking) != cudaSuccess ||
        !allocate(b.data, words) || !allocate(b.starts, offsets) || !allocate(b.table, cells) ||
        cudaMemcpyAsync(b.data, p->data, words*sizeof(uint32_t), cudaMemcpyHostToDevice, b.stream) != cudaSuccess ||
        cudaMemcpyAsync(b.starts, p->starts, offsets*sizeof(uint32_t), cudaMemcpyHostToDevice, b.stream) != cudaSuccess)
        return 0;
    cudaLaunchConfig_t cfg{};
    cfg.gridDim = dim3(p->paths);
    cfg.blockDim = dim3(p->width);
    cfg.stream = b.stream;
    return cudaLaunchKernelEx(&cfg, flow_paths, b.data, b.starts, p->width, b.table) == cudaSuccess &&
        cudaMemcpyAsync(p->table, b.table, cells*sizeof(uint32_t), cudaMemcpyDeviceToHost, b.stream) == cudaSuccess &&
        cudaStreamSynchronize(b.stream) == cudaSuccess;
}
