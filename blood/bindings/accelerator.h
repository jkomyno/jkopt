#ifndef JKOPT_ACCELERATOR_H
#define JKOPT_ACCELERATOR_H

#include <stddef.h>
#include <stdint.h>

// The solver sends one [A transpose, A, Q] CSR plan for the lifetime of a
// solve. Each advance starts at zero correction around a new f64 center.
typedef struct {
    const uint8_t *shader;
    size_t shader_bytes;
    uint64_t n, m, rows, cols, single;
    const uint64_t *ptr, *col;
    const double *val;
    size_t nnz;
} JkPlan;

typedef struct {
    void *(*create)(const JkPlan *);
    int32_t (*advance)(void *, uint64_t, const double *, double *);
    void (*release)(void *);
} JkDriver;

// Six words per stage: demand, capacity, setup, unit, holding, stock limit.
// The table stores stage-major costs. starts includes zero and the final end.
// This separate optional symbol keeps the PDHG v1 driver ABI unchanged.
typedef struct {
    const uint8_t *shader;
    size_t shader_bytes;
    const uint32_t *data, *starts;
    uint32_t *table;
    uint32_t stages, paths, width;
} JkFlow;

typedef int32_t (*JkFlowEntry)(const JkFlow *);

#ifdef __cplusplus
extern "C"
#endif
int32_t jkopt_driver_flow_v1(const JkFlow *);

#ifdef __cplusplus
extern "C"
#endif
const JkDriver *jkopt_driver_v1(void);
#endif
