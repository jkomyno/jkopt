#pragma once
#include <cmath>
#include <cstdint>

#ifdef __CUDACC__
#define JK_FN __host__ __device__ inline
#else
#define JK_FN inline
#endif

// The first n rows hold A transpose, the next m hold A, and the final n
// hold Q. Each card owns a rectangular tile and zeros all other products.
// A reduction before each projection keeps the replicated states identical.
template<class T>
struct DeviceMatrix {
    uint32_t n, m;
    const uint32_t *offset, *col;
    const T *val;
};

template<class T>
JK_FN T tile_sum(DeviceMatrix<T> a, uint32_t row, const T *state, bool dual) {
    T sum = 0;
    for (uint32_t k = a.offset[row]; k < a.offset[row + 1]; ++k) {
        uint32_t j = a.col[k];
        T x = dual ? 2 * state[a.n + a.m + j] - state[j] :
              row < a.n ? state[a.n + j] : state[j];
        sum += a.val[k] * x;
    }
    return sum;
}

template<class T>
JK_FN T bounded(T v, T lo, T hi) {
    return v < lo ? lo : (v > hi ? hi : v);
}

template<class T>
JK_FN void primal_step(uint32_t n, uint32_t m, uint32_t j, const T *metric, const T *product, T *state) {
    const T *c = metric + 4ULL*j;
    state[n+m+j] = bounded(state[j] - c[3]*(c[2] - product[j]), c[0], c[1]);
}

template<class T>
JK_FN void dual_step(uint32_t n, uint32_t i, const T *metric, const T *product, T *state) {
    const T *c = metric + 4ULL*(n+i);
    T *y = state + n;
    if (c[3] > 0) {
        T v = product[i] - (c[2]+y[i])/c[3];
        T b = bounded(v, c[0], c[1]);
        y[i] = v == b ? -c[2] : y[i] - c[3]*(product[i]-b);
        return;
    }
    // Only the cone head has a nonzero dimension.
    if (!c[1]) return;
    uint32_t end = i + static_cast<uint32_t>(c[1]);
    T norm = 0;
    for (uint32_t k = i; k < end; ++k) {
        const T *b = metric + 4ULL*(n+k);
        y[k] += b[2] + b[3]*(b[0]+product[k]);
        if (k > i) norm = hypot(norm, y[k]);
    }
    if (norm > y[i]) {
        y[i] = norm <= -y[i] ? T(0) : (norm+y[i])/2;
        T scale = norm == 0 ? T(0) : y[i]/norm;
        for (uint32_t k = i+1; k < end; ++k) y[k] *= scale;
    }
    for (uint32_t k = i; k < end; ++k) y[k] -= metric[4ULL*(n+k)+2];
}
#undef JK_FN
