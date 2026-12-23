// Keep Foundation and Metal out of CPU processes. Resolve only the sibling
// library installed alongside this executable. A missing driver is an error.
#include <dlfcn.h>
#include <pthread.h>
#include <stddef.h>
#include <stdint.h>

typedef int32_t (*available_fn)(void);
typedef uint64_t (*create_fn)(const uint8_t *, size_t, uint64_t,
                              const uint32_t *, size_t, const uint32_t *, size_t,
                              const float *, size_t);
typedef uint64_t (*advance_fn)(uint64_t, uint64_t, const float *, size_t, float *, size_t);
typedef void (*release_fn)(uint64_t);

static pthread_once_t once = PTHREAD_ONCE_INIT;
static available_fn available;
static create_fn create;
static advance_fn advance;
static release_fn release;

static void load_metal(void) {
    void *lib = dlopen("@loader_path/jkopt-metal.dylib", RTLD_LOCAL | RTLD_NOW | RTLD_FIRST);
    if (!lib) return;
    available = (available_fn)dlsym(lib, "jkopt_metal_available");
    create = (create_fn)dlsym(lib, "jkopt_metal_create");
    advance = (advance_fn)dlsym(lib, "jkopt_metal_advance");
    release = (release_fn)dlsym(lib, "jkopt_metal_release");
    if (!create || !advance || !release || !available) {
        available = NULL;
        dlclose(lib);
    }
}

int32_t jkopt_metal_available(void) {
    pthread_once(&once, load_metal);
    return available && available();
}

uint64_t jkopt_metal_create(const uint8_t *src, size_t len, uint64_t n,
                            const uint32_t *ptr, size_t rows, const uint32_t *col,
                            size_t indices, const float *val, size_t values) {
    pthread_once(&once, load_metal);
    if (!available) return 0;
    return create(src, len, n, ptr, rows, col, indices, val, values);
}

uint64_t jkopt_metal_advance(uint64_t batch, uint64_t steps, const float *metric,
                            size_t count, float *state, size_t size) {
    return advance(batch, steps, metric, count, state, size);
}

void jkopt_metal_release(uint64_t batch) { release(batch); }
