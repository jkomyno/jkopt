#include <stdatomic.h>
#include <stdint.h>
#include <stdlib.h>
#include <math.h>

static _Thread_local const char *last_error = "";

const char *jkopt_abi_error(void) { return last_error; }

int32_t jkopt_abi_fail(int32_t code, const char *message) {
    last_error = message;
    return code;
}

typedef struct {
    _Atomic uint64_t refs, iterations, nodes;
    _Atomic double incumbent, bound;
    _Atomic int32_t cancelled;
} Control;

Control *jkopt_abi_new(void) {
    Control *p = calloc(1, sizeof(*p));
    if (p) {
        p->refs = 1;
        p->incumbent = NAN;
        p->bound = NAN;
    }
    return p;
}

void jkopt_abi_retain(Control *p) {
    if (p) atomic_fetch_add(&p->refs, 1);
}

void jkopt_abi_release(Control *p) {
    if (p && atomic_fetch_sub(&p->refs, 1) == 1) free(p);
}

int32_t jkopt_abi_cancel(Control *p, int32_t request) {
    if (!p) return 0;
    if (request >= 0) p->cancelled = request;
    return p->cancelled;
}

int32_t jkopt_abi_poll(uint64_t raw) { return jkopt_abi_cancel((Control *)(uintptr_t)raw, -1); }

void jkopt_abi_update(uint64_t raw, uint64_t it, uint64_t nodes, double value, double bound) {
    Control *p = (Control *)(uintptr_t)raw;
    if (!p) return;
    p->iterations = it;
    p->nodes = nodes;
    p->incumbent = value;
    p->bound = bound;
}

typedef struct {
    uint64_t iterations, nodes;
    double incumbent, bound;
} Progress;

void jkopt_abi_progress(const Control *p, Progress *out) {
    *out = (Progress){ p->iterations, p->nodes, p->incumbent, p->bound };
}
