// macOS host for the shader in metal.blood. Each solve owns its buffers and
// command queue. The device and compiled pipeline are shared across solves.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <dispatch/dispatch.h>

@interface JKMetalBatch : NSObject {
@public
    id<MTLCommandQueue> queue;
    id<MTLComputePipelineState> step;
    id<MTLBuffer> data[5];
    uint32_t n, m;
}
@end

@implementation JKMetalBatch
@end

int32_t jkopt_metal_available(void) {
    @autoreleasepool {
        return MTLCreateSystemDefaultDevice() != nil;
    }
}

static id<MTLComputePipelineState> compileStep(const uint8_t *source, size_t length) {
    static dispatch_once_t once;
    static id<MTLComputePipelineState> pipeline;
    dispatch_once(&once, ^{
        id<MTLDevice> device = MTLCreateSystemDefaultDevice();
        if (!device) return;
        NSString *text = [[NSString alloc] initWithBytes:source
                                                length:length
                                              encoding:NSUTF8StringEncoding];
        MTLCompileOptions *options = [MTLCompileOptions new];
        // Unbounded intervals use infinities, so fast math is inappropriate.
        options.mathMode = MTLMathModeSafe;
        NSError *error = nil;
        id<MTLLibrary> lib = [device newLibraryWithSource:text options:options error:&error];
        id<MTLFunction> fn = [lib newFunctionWithName:@"stepLP"];
        if (fn) pipeline = [device newComputePipelineStateWithFunction:fn error:&error];
        if (!pipeline) NSLog(@"jkopt Metal pipeline failed: %@", error);
    });
    return pipeline;
}

uint64_t jkopt_metal_create(const uint8_t *source, size_t length, uint64_t n,
                            const uint32_t *ptr, size_t offsets,
                            const uint32_t *col, size_t indices,
                            const float *val, size_t values) {
    @autoreleasepool {
        if (!n || offsets <= n || offsets - 1 > UINT32_MAX || indices != values) return 0;
        JKMetalBatch *batch = [JKMetalBatch new];
        batch->step = compileStep(source, length);
        id<MTLDevice> device = batch->step.device;
        batch->queue = [device newCommandQueue];
        if (!batch->queue) return 0;
        batch->n = (uint32_t)n;
        batch->m = (uint32_t)(offsets - 1 - n);
        MTLResourceOptions shared = MTLResourceStorageModeShared;
        size_t rows = offsets - 1;
        if (MAX(indices, rows * 4) > device.maxBufferLength / 4) return 0;
        batch->data[0] = [device newBufferWithBytes:ptr length:offsets * 4 options:shared];
        batch->data[1] = [device newBufferWithLength:MAX(indices, 1) * 4 options:shared];
        batch->data[2] = [device newBufferWithLength:MAX(values, 1) * 4 options:shared];
        batch->data[3] = [device newBufferWithLength:rows * 16 options:shared];
        batch->data[4] = [device newBufferWithLength:rows * 8 options:shared];
        for (int i = 0; i < 5; i++) if (!batch->data[i]) return 0;
        if (indices) {
            memcpy(batch->data[1].contents, col, indices * 4);
            memcpy(batch->data[2].contents, val, values * 4);
        }
        return (uint64_t)(__bridge_retained void *)batch;
    }
}

// One synchronous checkpoint. Never retain a caller-owned pointer across calls.
uint64_t jkopt_metal_advance(uint64_t raw, uint64_t steps,
                            const float *params, size_t count,
                            float *state, size_t capacity) {
    @autoreleasepool {
        JKMetalBatch *batch = (__bridge JKMetalBatch *)(void *)raw;
        if (!batch || count * 4 != batch->data[3].length ||
            capacity * 4 != batch->data[4].length) return UINT64_MAX;
        memcpy(batch->data[3].contents, params, count * 4);
        memset(batch->data[4].contents, 0, capacity * 4);
        id<MTLCommandBuffer> cb = [batch->queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
        if (!enc) return UINT64_MAX;
        [enc setComputePipelineState:batch->step];
        for (int i = 0; i < 5; i++) [enc setBuffer:batch->data[i] offset:0 atIndex:i];
        NSUInteger width = MIN(batch->step.maxTotalThreadsPerThreadgroup, 128);
        for (uint64_t k = 0; k < steps; k++) {
            for (uint32_t phase = 0; phase < 2; phase++) {
                uint32_t size = phase ? batch->m : batch->n;
                if (!size) continue;
                uint32_t offset = phase ? batch->n : 0;
                [enc setBytes:&offset length:4 atIndex:5];
                [enc dispatchThreads:MTLSizeMake(size, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(width, 1, 1)];
                [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
            }
        }
        [enc endEncoding];
        [cb commit];
        [cb waitUntilCompleted];
        if (cb.status != MTLCommandBufferStatusCompleted) return UINT64_MAX;
        memcpy(state, batch->data[4].contents, capacity * 4);
        return (uint64_t)((cb.GPUEndTime - cb.GPUStartTime) * 1e9);
    }
}

void jkopt_metal_release(uint64_t raw) {
    @autoreleasepool {
        (void)(__bridge_transfer JKMetalBatch *)(void *)raw;
    }
}
