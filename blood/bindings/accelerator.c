#include "accelerator.h"
#include <stdlib.h>
#ifdef _WIN32
#include <windows.h>
#include <wchar.h>

// A Python process can have an unrelated working directory and executable.
// Resolve the module owning this loader, then load only a sibling DLL.
static const JkDriver *wgpu, *cuda;
static JkFlowEntry wgpu_flow, cuda_flow;
static INIT_ONCE wgpu_once = INIT_ONCE_STATIC_INIT, cuda_once = INIT_ONCE_STATIC_INIT;

static BOOL CALLBACK load_driver(PINIT_ONCE once, PVOID parameter, PVOID *result) {
    (void)parameter;
    (void)result;
    HMODULE module;
    if (!GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
                            GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                            (LPCWSTR)&wgpu_once, &module)) return TRUE;
    wchar_t path[32768];
    const DWORD capacity = sizeof(path) / sizeof(*path);
    DWORD length = GetModuleFileNameW(module, path, capacity);
    if (!length || length >= capacity) return TRUE;
    wchar_t *base = wcsrchr(path, L'\\');
    if (!base) return TRUE;
    ++base;
    const wchar_t *name = once == &wgpu_once ? L"jkopt-wgpu.dll" : L"jkopt-cuda.dll";
    size_t count = wcslen(name) + 1;
    if (count > capacity - (size_t)(base - path)) return TRUE;
    wmemcpy(base, name, count);
    HMODULE lib = LoadLibraryExW(path, NULL, LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR |
                                LOAD_LIBRARY_SEARCH_SYSTEM32);
    if (!lib) return TRUE;
    const JkDriver *(*entry)(void) = (const JkDriver *(*)(void))GetProcAddress(lib, "jkopt_driver_v1");
    const JkDriver *api = entry ? entry() : NULL;
    if (!api || !api->create || !api->advance || !api->release) {
        FreeLibrary(lib);
        return TRUE;
    }
    JkFlowEntry flow = (JkFlowEntry)GetProcAddress(lib, "jkopt_driver_flow_v1");
    if (once == &wgpu_once) { wgpu = api; wgpu_flow = flow; }
    else { cuda = api; cuda_flow = flow; }
    return TRUE;
}

static const JkDriver *driver(uint64_t device) {
    if (device == 1) { InitOnceExecuteOnce(&wgpu_once, load_driver, NULL, NULL); return wgpu; }
    if (device == 2) { InitOnceExecuteOnce(&cuda_once, load_driver, NULL, NULL); return cuda; }
    return NULL;
}
#else
#include <dlfcn.h>
#include <pthread.h>

// Load each driver once, relative to the CLI or native extension. Keep CPU
// clients independent of both drivers and their transitive dependencies.
static const JkDriver *wgpu, *cuda;
static JkFlowEntry wgpu_flow, cuda_flow;
static pthread_once_t wgpu_once = PTHREAD_ONCE_INIT, cuda_once = PTHREAD_ONCE_INIT;
static const JkDriver *load(const char *name, JkFlowEntry *flow) {
    void *lib = dlopen(name, RTLD_LOCAL | RTLD_NOW);
    if (!lib) return NULL;
    const JkDriver *(*entry)(void) = (const JkDriver *(*)(void))dlsym(lib, "jkopt_driver_v1");
    const JkDriver *api = entry ? entry() : NULL;
    if (api && api->create && api->advance && api->release) {
        *flow = (JkFlowEntry)dlsym(lib, "jkopt_driver_flow_v1");
        return api;
    }
    dlclose(lib);
    return NULL;
}
#ifdef __APPLE__
#define DRIVER(name) "@loader_path/jkopt-" name ".dylib"
#else
#define DRIVER(name) "$ORIGIN/jkopt-" name ".so"
#endif
static void load_wgpu(void) { wgpu = load(DRIVER("wgpu"), &wgpu_flow); }
static void load_cuda(void) { cuda = load(DRIVER("cuda"), &cuda_flow); }
static const JkDriver *driver(uint64_t device) {
    if (device == 1) { pthread_once(&wgpu_once, load_wgpu); return wgpu; }
    if (device == 2) { pthread_once(&cuda_once, load_cuda); return cuda; }
    return NULL;
}

#endif

typedef struct {
    const JkDriver *api;
    void *data;
    size_t metric, state;
} Context;

uint64_t jkopt_gpu_create(uint64_t device, const uint8_t *source, size_t length,
                          uint64_t n, uint64_t m, uint64_t rows, uint64_t cols, uint64_t single,
                          const uint64_t *ptr, size_t pointers, const uint64_t *col, size_t columns,
                          const double *val, size_t values) {
    const JkDriver *api = driver(device);
    if (!api || n > UINT32_MAX || m > UINT32_MAX || !n || !rows || !cols ||
        columns != values || values > UINT32_MAX || pointers != 2*n+m+1) return 0;
    JkPlan p = {source, length, n, m, rows, cols, single, ptr, col, val, values};
    Context *ctx = calloc(1, sizeof(*ctx));
    if (!ctx) return 0;
    ctx->api = api;
    ctx->data = api->create(&p);
    if (!ctx->data) { free(ctx); return 0; }
    ctx->metric = 4*(n+m);
    ctx->state = 2*n+m;
    return (uintptr_t)ctx;
}

int32_t jkopt_gpu_advance(uint64_t handle, uint64_t count, const double *metric,
                          size_t len, double *state, size_t size) {
    Context *ctx = (Context *)(uintptr_t)handle;
    if (!ctx || ctx->metric != len || ctx->state != size) return 0;
    return ctx->api->advance(ctx->data, count, metric, state);
}

void jkopt_gpu_release(uint64_t handle) {
    Context *ctx = (Context *)(uintptr_t)handle;
    ctx->api->release(ctx->data);
    free(ctx);
}

int32_t jkopt_gpu_present(uint64_t device) { return driver(device) != NULL; }

// Bound every allocation, index and u32 transition before entering a driver.
// The reserved unreachable cost plus any transition is below 2,000,000,000.
int32_t jkopt_gpu_flow(uint64_t device, const uint8_t *source, size_t length,
                       const uint32_t *data, size_t words, const uint32_t *starts,
                       size_t offsets, uint64_t width, uint32_t *table, size_t cells) {
    if (!data || !starts || !table || !words || words % 6 || words > 6 * 4096 ||
        offsets < 2 || offsets > words / 6 + 1 || starts[0] || starts[offsets-1] != words / 6 ||
        !width || width > 128 || cells != width * (words / 6)) return -1;
    for (size_t i = 1; i < offsets; ++i)
        if (starts[i] <= starts[i-1]) return -1;
    uint64_t max_cost = 0;
    for (size_t i = 0; i < words; i += 6) {
        for (size_t k = 0; k < 6; ++k) if (data[i+k] > UINT16_MAX) return -1;
        if (data[i+5] >= width) return -1;
        max_cost += data[i+2] + (uint64_t)data[i+1]*data[i+3] + (uint64_t)data[i+4]*data[i+5];
        if (max_cost >= 1000000000) return -1;
    }
    if (!driver(device)) return -1;
    JkFlowEntry solve = device == 1 ? wgpu_flow : cuda_flow;
    if (!solve) return -1;
    JkFlow plan = {source, length, data, starts, table,
                   (uint32_t)(words / 6), (uint32_t)(offsets - 1), (uint32_t)width};
    return solve(&plan);
}
