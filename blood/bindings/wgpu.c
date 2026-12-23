// WebGPU native transport. Shaders live in webgpu.blood and accelerator.blood.
#include "accelerator.h"
#include <wgpu.h>
#include <math.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    WGPUInstance instance;
    WGPUAdapter adapter;
    WGPUDevice device;
    WGPUQueue queue;
    WGPUBuffer data[5], readback;
    WGPUBindGroup group;
    WGPUComputePipeline pipelines[3];
    size_t n, m;
    float *metric;
    atomic_int failed;
} Batch;

static void release(void *handle) {
    Batch *b = handle;
    if (!b) return;
    if (b->group) wgpuBindGroupRelease(b->group);
    for (size_t i = 0; i < 3; i++)
        if (b->pipelines[i]) wgpuComputePipelineRelease(b->pipelines[i]);
    for (size_t i = 0; i < 5; i++)
        if (b->data[i]) wgpuBufferRelease(b->data[i]);
    if (b->readback) wgpuBufferRelease(b->readback);
    if (b->queue) wgpuQueueRelease(b->queue);
    if (b->device) wgpuDeviceRelease(b->device);
    if (b->adapter) wgpuAdapterRelease(b->adapter);
    if (b->instance) wgpuInstanceRelease(b->instance);
    free(b->metric);
    free(b);
}

static void adapter_ready(WGPURequestAdapterStatus status, WGPUAdapter adapter,
                          WGPUStringView msg, void *ctx, void *unused) {
    if (status == WGPURequestAdapterStatus_Success) ((Batch *)ctx)->adapter = adapter;
}
static void device_ready(WGPURequestDeviceStatus status, WGPUDevice device,
                         WGPUStringView msg, void *ctx, void *unused) {
    if (status == WGPURequestDeviceStatus_Success) ((Batch *)ctx)->device = device;
}
static void failed(WGPUDevice const *device, WGPUErrorType type, WGPUStringView msg,
                   void *ctx, void *unused) {
    atomic_store(&((Batch *)ctx)->failed, 1);
}
static void mapped(WGPUMapAsyncStatus status, WGPUStringView msg, void *ctx, void *unused) {
    *(int *)ctx = status == WGPUMapAsyncStatus_Success;
}

static int init_device(Batch *b) {
    b->instance = wgpuCreateInstance(NULL);
    if (!b->instance) return 0;
    // wgpu-native resolves adapter and device requests inline.
    WGPURequestAdapterCallbackInfo ac = WGPU_REQUEST_ADAPTER_CALLBACK_INFO_INIT;
    ac.mode = WGPUCallbackMode_AllowSpontaneous;
    ac.callback = adapter_ready;
    ac.userdata1 = b;
    wgpuInstanceRequestAdapter(b->instance, NULL, ac);
    if (!b->adapter) return 0;
    WGPUDeviceDescriptor dd = WGPU_DEVICE_DESCRIPTOR_INIT;
    dd.uncapturedErrorCallbackInfo.callback = failed;
    dd.uncapturedErrorCallbackInfo.userdata1 = b;
    WGPURequestDeviceCallbackInfo dc = WGPU_REQUEST_DEVICE_CALLBACK_INFO_INIT;
    dc.mode = WGPUCallbackMode_AllowSpontaneous;
    dc.callback = device_ready;
    dc.userdata1 = b;
    wgpuAdapterRequestDevice(b->adapter, &dd, dc);
    if (!b->device) return 0;
    b->queue = wgpuDeviceGetQueue(b->device);
    return b->queue != NULL;
}

static WGPUBuffer buffer(Batch *b, size_t bytes, WGPUBufferUsage usage) {
    WGPUBufferDescriptor desc = WGPU_BUFFER_DESCRIPTOR_INIT;
    desc.size = bytes;
    desc.usage = usage;
    return wgpuDeviceCreateBuffer(b->device, &desc);
}

static int configure(Batch *b, const uint8_t *source, size_t length, const size_t *counts,
                     uint32_t buffers, const char *const *entry, size_t pipelines) {
    WGPUShaderSourceWGSL wgsl = WGPU_SHADER_SOURCE_WGSL_INIT;
    wgsl.code = (WGPUStringView){(const char *)source, length};
    WGPUShaderModuleDescriptor shader = WGPU_SHADER_MODULE_DESCRIPTOR_INIT;
    shader.nextInChain = &wgsl.chain;
    WGPUShaderModule module = wgpuDeviceCreateShaderModule(b->device, &shader);
    if (!module || b->failed) {
        if (module) wgpuShaderModuleRelease(module);
        return 0;
    }
    WGPUBindGroupLayoutEntry layout[5];
    WGPUBindGroupEntry entries[5];
    for (uint32_t i = 0; i < buffers; ++i) {
        layout[i] = WGPU_BIND_GROUP_LAYOUT_ENTRY_INIT;
        layout[i].binding = i;
        layout[i].visibility = WGPUShaderStage_Compute;
        layout[i].buffer.type = i == buffers - 1 ? WGPUBufferBindingType_Storage : WGPUBufferBindingType_ReadOnlyStorage;
        entries[i] = WGPU_BIND_GROUP_ENTRY_INIT;
        entries[i].binding = i;
        entries[i].size = counts[i] * 4;
        WGPUBufferUsage usage = WGPUBufferUsage_Storage | WGPUBufferUsage_CopyDst;
        if (i == buffers - 1) usage |= WGPUBufferUsage_CopySrc;
        entries[i].buffer = b->data[i] = buffer(b, entries[i].size, usage);
        if (!b->data[i] || b->failed) { wgpuShaderModuleRelease(module); return 0; }
    }
    b->readback = buffer(b, counts[buffers - 1] * 4, WGPUBufferUsage_MapRead | WGPUBufferUsage_CopyDst);
    WGPUBindGroupLayoutDescriptor ld = WGPU_BIND_GROUP_LAYOUT_DESCRIPTOR_INIT;
    ld.entryCount = buffers;
    ld.entries = layout;
    WGPUBindGroupLayout group = wgpuDeviceCreateBindGroupLayout(b->device, &ld);
    WGPUPipelineLayoutDescriptor pd = WGPU_PIPELINE_LAYOUT_DESCRIPTOR_INIT;
    pd.bindGroupLayoutCount = 1;
    pd.bindGroupLayouts = &group;
    WGPUPipelineLayout pipeline = wgpuDeviceCreatePipelineLayout(b->device, &pd);
    WGPUBindGroupDescriptor gd = WGPU_BIND_GROUP_DESCRIPTOR_INIT;
    gd.layout = group;
    gd.entryCount = buffers;
    gd.entries = entries;
    b->group = wgpuDeviceCreateBindGroup(b->device, &gd);
    for (size_t i = 0; i < pipelines && !b->failed; ++i) {
        WGPUComputePipelineDescriptor cd = WGPU_COMPUTE_PIPELINE_DESCRIPTOR_INIT;
        cd.layout = pipeline;
        cd.compute.module = module;
        cd.compute.entryPoint = (WGPUStringView){entry[i], WGPU_STRLEN};
        b->pipelines[i] = wgpuDeviceCreateComputePipeline(b->device, &cd);
        if (!b->pipelines[i]) b->failed = 1;
    }
    wgpuPipelineLayoutRelease(pipeline);
    wgpuBindGroupLayoutRelease(group);
    wgpuShaderModuleRelease(module);
    return !b->failed && b->group && b->readback;
}

static void *create(const JkPlan *p) {
    if (!p->single || p->rows != 1 || p->cols != 1 ||
        p->n > 65535*64 || p->m > 65535*64) return NULL;
    Batch *b = calloc(1, sizeof(*b));
    if (!b) return NULL;
    b->n = p->n;
    b->m = p->m;
    const size_t nnz = p->nnz ? p->nnz : 1;
    const size_t counts[] = {2*b->n+b->m+1, nnz, nnz, 4*(b->n+b->m), 2*b->n+b->m};
    const char *entry[] = {"primal", "dual", "commit"};
    if (!init_device(b) || !configure(b, p->shader, p->shader_bytes, counts, 5, entry, 3)) {
        release(b);
        return NULL;
    }
    size_t len = 2*b->n+b->m+1;
    uint32_t *idx = malloc(4*(len > p->nnz ? len : p->nnz));
    float *val = malloc(4*(p->nnz + 1));
    b->metric = malloc(16*(b->n+b->m));
    if (!idx || !val || !b->metric) { free(idx); free(val); release(b); return NULL; }
    for (size_t i = 0; i < len; ++i) idx[i] = (uint32_t)p->ptr[i];
    wgpuQueueWriteBuffer(b->queue, b->data[0], 0, idx, len * 4);
    for (size_t i = 0; i < p->nnz; ++i) {
        idx[i] = (uint32_t)p->col[i];
        val[i] = (float)p->val[i];
        if (!isfinite(val[i]) || (val[i] == 0 && p->val[i] != 0)) b->failed = 1;
    }
    if (p->nnz) {
        wgpuQueueWriteBuffer(b->queue, b->data[1], 0, idx, p->nnz * 4);
        wgpuQueueWriteBuffer(b->queue, b->data[2], 0, val, p->nnz * 4);
    }
    free(idx);
    free(val);
    if (b->failed) { release(b); return NULL; }
    return b;
}

static int32_t submit(Batch *b, WGPUCommandEncoder encoder, WGPUBuffer output, size_t bytes,
                      double *state, uint32_t *table) {
    wgpuCommandEncoderCopyBufferToBuffer(encoder, output, 0, b->readback, 0, bytes);
    WGPUCommandBuffer cmd = wgpuCommandEncoderFinish(encoder, NULL);
    wgpuCommandEncoderRelease(encoder);
    wgpuQueueSubmit(b->queue, 1, &cmd);
    wgpuCommandBufferRelease(cmd);
    int ok = 0;
    WGPUBufferMapCallbackInfo info = WGPU_BUFFER_MAP_CALLBACK_INFO_INIT;
    info.mode = WGPUCallbackMode_AllowSpontaneous;
    info.callback = mapped;
    info.userdata1 = &ok;
    wgpuBufferMapAsync(b->readback, WGPUMapMode_Read, 0, bytes, info);
    wgpuDevicePoll(b->device, 1, NULL);
    if (!ok) return 0;
    const void *result = wgpuBufferGetConstMappedRange(b->readback, 0, bytes);
    if (result && table) memcpy(table, result, bytes);
    if (result && state)
        for (size_t i = 0; i < bytes / 4; ++i) state[i] = ((const float *)result)[i];
    wgpuBufferUnmap(b->readback);
    return result && !b->failed;
}

static int32_t advance(void *handle, uint64_t count, const double *metric, double *state) {
    Batch *b = handle;
    for (size_t i = 0; i < 4*(b->n+b->m); i++) {
        b->metric[i] = (float)metric[i];
        if (isnan(metric[i]) || (!isfinite(b->metric[i]) && (isfinite(metric[i]) || i % 4 >= 2)) ||
            (i % 4 == 3 && b->metric[i] == 0)) return 0;
    }
    size_t bytes = 4*(2*b->n+b->m);
    wgpuQueueWriteBuffer(b->queue, b->data[3], 0, b->metric, 16*(b->n+b->m));
    WGPUCommandEncoder encoder = wgpuDeviceCreateCommandEncoder(b->device, NULL);
    wgpuCommandEncoderClearBuffer(encoder, b->data[4], 0, bytes);
    WGPUComputePassEncoder pass = wgpuCommandEncoderBeginComputePass(encoder, NULL);
    wgpuComputePassEncoderSetBindGroup(pass, 0, b->group, 0, NULL);
    for (uint64_t step = 0; step < count; ++step) {
        for (size_t i = 0; i < 3; i++) {
            uint32_t groups = ((i == 1 ? b->m : b->n) + 63) / 64;
            if (!groups) continue;
            wgpuComputePassEncoderSetPipeline(pass, b->pipelines[i]);
            wgpuComputePassEncoderDispatchWorkgroups(pass, groups, 1, 1);
        }
    }
    wgpuComputePassEncoderEnd(pass);
    wgpuComputePassEncoderRelease(pass);
    return submit(b, encoder, b->data[4], bytes, state, NULL);
}

const JkDriver *jkopt_driver_v1(void) {
    static const JkDriver api = {create, advance, release};
    return &api;
}

int32_t jkopt_driver_flow_v1(const JkFlow *p) {
    Batch *b = calloc(1, sizeof(*b));
    if (!b) return 0;
    const size_t counts[] = {p->stages*6, p->paths+1, p->stages*p->width};
    const char *entry[] = {"paths"};
    if (!init_device(b) || !configure(b, p->shader, p->shader_bytes, counts, 3, entry, 1)) {
        release(b);
        return 0;
    }
    wgpuQueueWriteBuffer(b->queue, b->data[0], 0, p->data, counts[0]*4);
    wgpuQueueWriteBuffer(b->queue, b->data[1], 0, p->starts, counts[1]*4);
    WGPUCommandEncoder encoder = wgpuDeviceCreateCommandEncoder(b->device, NULL);
    WGPUComputePassEncoder pass = wgpuCommandEncoderBeginComputePass(encoder, NULL);
    wgpuComputePassEncoderSetBindGroup(pass, 0, b->group, 0, NULL);
    wgpuComputePassEncoderSetPipeline(pass, b->pipelines[0]);
    wgpuComputePassEncoderDispatchWorkgroups(pass, p->paths, 1, 1);
    wgpuComputePassEncoderEnd(pass);
    wgpuComputePassEncoderRelease(pass);
    int ok = submit(b, encoder, b->data[2], counts[2]*4, NULL, p->table);
    release(b);
    return ok;
}
