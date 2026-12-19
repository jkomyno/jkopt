// Apple Silicon main-thread instruction sampler, loaded only in profile replays.
// Record PCs without stopping the solver for unwinding or symbol resolution.
#include <dlfcn.h>
#include <mach/mach.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static struct {
    uint64_t ns;
    uintptr_t pc;
} samples[100000];
static size_t count;
static pthread_t worker;
static thread_t target;
static atomic_bool done;
static FILE *output;

static void *poll_pc(void *unused) {
    (void)unused;
    while (!atomic_load(&done) && count < sizeof(samples) / sizeof(samples[0])) {
        arm_thread_state64_t state;
        mach_msg_type_number_t size = ARM_THREAD_STATE64_COUNT;
        if (thread_get_state(target, ARM_THREAD_STATE64, (thread_state_t)&state,
                             &size) != KERN_SUCCESS)
            break;
        samples[count].ns = clock_gettime_nsec_np(CLOCK_REALTIME);
        samples[count++].pc = arm_thread_state64_get_pc(state);
        nanosleep(&(struct timespec){.tv_nsec = 200000}, NULL);
    }
    return NULL;
}

__attribute__((constructor)) static void start_sampling(void) {
    const char *path = getenv("JKOPT_SAMPLES");
    if (!path) return;
    output = fopen(path, "wx");
    target = pthread_mach_thread_np(pthread_self());
    if (!output || pthread_create(&worker, NULL, poll_pc, NULL)) abort();
}

__attribute__((destructor)) static void finish_sampling(void) {
    if (!output) return;
    atomic_store(&done, 1);
    pthread_join(worker, NULL);
    for (size_t i = 0; i < count; ++i) {
        Dl_info info;
        const char *name = dladdr((void *)samples[i].pc, &info) && info.dli_sname
                               ? info.dli_sname : "?";
        fprintf(output, "%llu\t%s\n", (unsigned long long)samples[i].ns, name);
    }
    if (fclose(output)) abort();
}
