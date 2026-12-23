// Exercise the arithmetic compiled into the CUDA kernels on hosts without
// a CUDA toolkit. This does not test device execution or synchronization.
#include "cuda_math.cuh"
#include <cassert>
#include <limits>

template<class T> void run() {
    // A = [1 1; 1 3], c = [-1 -2]. The first pair of rows is A transpose.
    const uint32_t offsets[] = {0, 2, 4, 6, 8, 8, 8};
    const uint32_t cols[] = {0, 1, 0, 1, 0, 1, 0, 1};
    const T vals[] = {1, 1, 1, 3, 1, 1, 1, 3};
    const DeviceMatrix<T> a{2, 2, offsets, cols, vals};
    T inf = std::numeric_limits<T>::infinity();
    const T metric[] = {0, inf, -1, T(.475), 0, inf, -2, T(.2375),
                        -inf, 4, 0, T(.475), -inf, 6, 0, T(.2375)};
    T state[6] = {}, product[2];
    for (int step = 0; step < 1024; ++step) {
        for (int j = 0; j < 2; ++j) product[j] = tile_sum(a, j, state, false);
        for (int j = 0; j < 2; ++j) primal_step(2, 2, j, metric, product, state);
        for (int i = 0; i < 2; ++i) product[i] = tile_sum(a, i+2, state, true);
        for (int i = 0; i < 2; ++i) dual_step(2, i, metric, product, state);
        state[0] = state[4];
        state[1] = state[5];
    }
    assert(std::abs(state[0]-3) < 1e-5 && std::abs(state[1]-1) < 1e-5);
    assert(std::abs(state[2]+.5) < 1e-5 && std::abs(state[3]+.5) < 1e-5);
    T cone[3] = {}, activity[3] = {};
    const T bounds[] = {0, 3, 0, -1, 3, 0, 0, -1, 4, 0, 0, -1};
    for (int i = 0; i < 3; ++i) dual_step(0, i, bounds, activity, cone);
    assert(cone[0] == 2.5 && cone[1] == -1.5 && cone[2] == -2);
}

int main() {
    run<float>();
    run<double>();
}
