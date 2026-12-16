import Foundation
import Metal

// Standalone Metal probe. Both layouts start resident on the device.
// Every product and partial sum is a small exactly representable integer.
guard let device = MTLCreateSystemDefaultDevice() else { fatalError("Metal is unavailable") }
let queue = device.makeCommandQueue()!
let sparse = CommandLine.arguments.dropFirst().first == "--csr"
let range = sparse ? "offsets[i]; k < offsets[i+1]" : "i*dims.z; k < (i+1)*dims.z"
let source = """
  #include <metal_stdlib>
  using namespace metal;
  kernel void score(device const uint* idx, device const float* a,
                    device const float* x, device float* out,
                    constant uint4& dims, device const uint* offsets, uint id [[thread_position_in_grid]], uint size [[threads_per_grid]]) {
      uint m = size / dims.y;
      uint i = dims.w == 2 ? id % m : id / dims.y;
      uint lane = dims.w == 2 ? id / m : id % dims.y;
      float sum = 0;
      for (uint k = \(range); ++k) {
          uint j = idx[k];
          sum += a[k] * x[dims.w == 1 ? j*dims.y + lane : lane*dims.x + j];
      }
      out[id] = max(0.f, sum - float(int(i%13)-6));
  }
  """
let lib = try device.makeLibrary(source: source, options: nil)
let pipeline = try device.makeComputePipelineState(function: lib.makeFunction(name: "score")!)
func buffer<T>(_ items: [T]) -> MTLBuffer {
  items.withUnsafeBytes {
    device.makeBuffer(bytes: $0.baseAddress!, length: $0.count, options: .storageModeShared)!
  }
}
print("rows\tcolumns\twidth\tlanes\tsimd\ttrial\tlayout\thost_us\tgpu_us")
let labels = ["strided", "packed", "row_parallel"]
var seed: UInt64 = 72
func random() -> Int {
  seed = seed &* 6_364_136_223_846_793_005 &+ 1
  return Int(seed >> 32)
}
func measure(_ n: Int, _ offsets: [UInt32], _ ids: [UInt32], width: Int) {
  let m = offsets.count - 1
  precondition(m > 0 && n > 0 && !ids.isEmpty && ids.allSatisfy { $0 < n })
  precondition(max(n, m) <= Int(UInt32.max) / 128)
  let starts = buffer(offsets)
  let a = ids.map { _ in Float(random() % 9 - 4) }
  let indices = buffer(ids)
  let coeff = buffer(a)
  for lanes in [31, 32, 128] {
    let out = device.makeBuffer(length: 4 * m * lanes, options: .storageModeShared)!
    for t in 0...9 {
      var xs = [Float](repeating: 0, count: n * lanes)
      var xt = xs
      for j in 0..<n {
        for lane in 0..<lanes {
          let v = Float(random() % 2)
          xs[lane * n + j] = v
          xt[j * lanes + lane] = v
        }
      }
      let inputs = [buffer(xs), buffer(xt)]
      var expected = [Float](repeating: 0, count: m * lanes)
      for i in 0..<m {
        for k in Int(offsets[i])..<Int(offsets[i + 1]) {
          for lane in 0..<lanes {
            expected[i * lanes + lane] += a[k] * xt[Int(ids[k]) * lanes + lane]
          }
        }
      }
      for b in 0...2 {
        let mode = (b + t) % 3
        var dims = SIMD4<UInt32>(UInt32(n), UInt32(lanes), UInt32(width), UInt32(mode))
        let start = DispatchTime.now().uptimeNanoseconds
        let cmd = queue.makeCommandBuffer()!
        let encoder = cmd.makeComputeCommandEncoder()!
        encoder.setComputePipelineState(pipeline)
        for (i, buf) in [indices, coeff, inputs[mode == 1 ? 1 : 0], out].enumerated() {
          encoder.setBuffer(buf, offset: 0, index: i)
        }
        encoder.setBytes(&dims, length: 16, index: 4)
        encoder.setBuffer(starts, offset: 0, index: 5)
        encoder.dispatchThreads(
          MTLSize(width: m * lanes, height: 1, depth: 1),
          threadsPerThreadgroup: MTLSize(width: 128, height: 1, depth: 1))
        encoder.endEncoding()
        cmd.commit()
        cmd.waitUntilCompleted()
        let elapsed = Double(DispatchTime.now().uptimeNanoseconds - start) / 1000
        precondition(cmd.status == .completed)
        let result = out.contents().assumingMemoryBound(to: Float.self)
        for i in 0..<m * lanes {
          let k = mode == 2 ? (i % lanes) * m + i / lanes : i
          precondition(result[k] == max(0, expected[i] - Float((i / lanes) % 13 - 6)))
        }
        if t > 0 {
          let gpu = (cmd.gpuEndTime - cmd.gpuStartTime) * 1e6
          let times = String(format: "%.2f\t%.2f", elapsed, gpu)
          print(
            "\(m)\t\(n)\t\(width)\t\(lanes)\t\(pipeline.threadExecutionWidth)\t\(t)\t\(labels[mode])\t\(times)"
          )
        }
      }
    }
  }
}

if sparse {
  guard let line = readLine(), let n = Int(line) else { fatalError("Expected column count") }
  var offsets: [UInt32] = [0]
  var ids: [UInt32] = []
  while let row = readLine() {
    let columns = row.split(separator: " ")
    precondition(4 * columns.count + 6 <= 1 << 24)
    for column in columns {
      guard let j = UInt32(column) else { fatalError("Invalid column index") }
      ids.append(j)
    }
    offsets.append(UInt32(ids.count))
  }
  measure(n, offsets, ids, width: 0)
} else {
  for (m, n, width) in [(512, 1024, 8), (4096, 4096, 16), (8192, 16384, 48)] {
    let ids = (0..<m * width).map { _ in UInt32(random() % n) }
    measure(n, (0...m).map { UInt32($0 * width) }, ids, width: width)
  }
}
