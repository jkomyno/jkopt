// Standalone Metal experiment for the dense assignment benchmark.
// Build with swiftc -O benchmarks/metal_auction.swift -o /tmp/auction.
import Foundation
import Metal

let source = """
#include <metal_stdlib>
using namespace metal;
// A single resident group owns the complete auction. One SIMD
// group prices a worker. All workers see the same prices per round.
kernel void auction(const device uint *cost [[buffer(0)]],
                    device uint *prices [[buffer(1)]],
                    device int *jobs [[buffer(2)]],
                    device uint *steps [[buffer(3)]],
                    constant uint2 &params [[buffer(4)]],
                    uint tid [[thread_index_in_threadgroup]],
                    uint size [[threads_per_threadgroup]],
                    uint lane [[thread_index_in_simdgroup]],
                    uint width [[threads_per_simdgroup]]) {
    uint n=params.x;
    threadgroup uint price[768];
    threadgroup int job[768], owner[768];
    threadgroup uint2 offer[768];
    threadgroup atomic_uint high[768], winner[768], filled;
    for (uint j=tid; j<n; j+=size) {
        price[j]=0;
        atomic_store_explicit(high+j,0u,memory_order_relaxed);
        atomic_store_explicit(winner+j,UINT_MAX,memory_order_relaxed);
    }
    uint rounds=0;
    for (int shift=24; ; shift=max(shift-3,int(params.y))) {
        if (tid==0) atomic_store_explicit(&filled,0u,memory_order_relaxed);
        for (uint j=tid; j<n; j+=size) {
            job[j]=-1;
            owner[j]=-1;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        for (;;) {
            for (uint i=tid/width; i<n; i+=size/width) {
                if (job[i]>=0) {
                    if (lane==0) offer[i]=uint2(n,0);
                    continue;
                }
                uint first=UINT_MAX, next=UINT_MAX, col=n;
                for (uint j=lane; j<n; j+=width) {
                    uint value=cost[i*n+j]+price[j];
                    if (value<first) {
                        next=first;
                        first=value;
                        col=j;
                    } else next=min(next,value);
                }
                uint best=simd_min(first);
                uint k=simd_min(first==best ? col:n);
                if (cost[i*n+i]+price[i]==best) k=i;
                uint second=simd_min(col==k ? next:first);
                if (lane==0) {
                    // Even at saturation, the next cost (<= 2^28) and
                    // increment (<= 2^24) fit without wrapping. Reject
                    // saturated prices on the host before reporting.
                    uint value=min(0xe0000000u,second-cost[i*n+k]+(1u<<shift));
                    offer[i]=uint2(k,value);
                    atomic_fetch_max_explicit(high+k,value,memory_order_relaxed);
                }
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
            for (uint i=tid; i<n; i+=size) {
                uint2 o=offer[i];
                if (o.x<n && o.y==atomic_load_explicit(high+o.x,memory_order_relaxed))
                    atomic_fetch_min_explicit(winner+o.x,i,memory_order_relaxed);
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
            for (uint j=tid; j<n; j+=size) {
                uint i=atomic_exchange_explicit(winner+j,UINT_MAX,memory_order_relaxed);
                if (i>=n) continue;
                int old=owner[j];
                if (old>=0) job[old]=-1;
                else atomic_fetch_add_explicit(&filled,1u,memory_order_relaxed);
                owner[j]=int(i);
                job[i]=int(j);
                price[j]=atomic_exchange_explicit(high+j,0u,memory_order_relaxed);
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
            ++rounds;
            if (rounds>=8192 || atomic_load_explicit(&filled,memory_order_relaxed)==n) break;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        if (rounds>=8192 || shift==int(params.y)) break;
    }
    for (uint j=tid; j<n; j+=size) {
        prices[j]=price[j];
        jobs[j]=job[j];
    }
    if (tid==0) *steps=rounds;
}
"""

enum Failure: Error { case unavailable, incomplete, overflow, invalid }
func now() -> Double { ProcessInfo.processInfo.systemUptime }

struct Answer {
    let rounds: Int
    let solve: Double
    let audit: Double
    let objective: Double
    let gap: Double

    var fields: String { "\(rounds)\t\(solve)\t\(audit)\t\(objective)\t\(gap)" }
}

// For lattice costs, a common shift of prices can make every selected
// column attain the row minimum after rounding. A row with integer
// regret d forbids exactly d shifts modulo the lattice spacing. The
// terminal auction increment makes the sum of those lengths < spacing.
func roundPrices(
    _ prices: UnsafeMutablePointer<UInt32>, _ jobs: UnsafePointer<Int32>,
    _ input: UnsafePointer<UInt32>, _ n: Int, _ spacing: Int
) throws {
    var blocked: [(Int, Int)] = []
    blocked.reserveCapacity(n)
    var shift = 0
    for i in 0..<n {
        let j = Int(jobs[i])
        guard (0..<n).contains(j) else { throw Failure.invalid }
        guard prices[i] < 0xe0000000 else { throw Failure.overflow }
        let chosen = Int(input[i*n+j]) + Int(prices[j])
        var best = chosen
        for k in 0..<n {
            best = min(best, Int(input[i*n+k]) + Int(prices[k]))
        }
        let regret = chosen - best
        if regret == 0 { continue }
        guard regret < spacing else { throw Failure.invalid }
        // A multiple of spacing lies in (best + shift, chosen + shift].
        let start = (spacing - chosen % spacing) % spacing
        let end = start + regret
        if end > spacing { shift = max(shift, end - spacing) }
        blocked.append((start, min(end, spacing)))
    }
    blocked.sort { $0.0 < $1.0 }
    for (start, end) in blocked {
        if start > shift { break }
        shift = max(shift, end)
    }
    guard shift < spacing else { throw Failure.invalid }
    for j in 0..<n {
        prices[j] = UInt32((Int(prices[j]) + shift) / spacing * spacing)
    }
}

final class Auction {
    let queue: MTLCommandQueue
    let stage: MTLComputePipelineState
    let buffers: [MTLBuffer]
    let n: Int
    let scale = Double(1 << 28)

    init(_ device: MTLDevice, size: Int) throws {
        guard (2...768).contains(size) else { throw Failure.invalid }
        n = size
        guard let q = device.makeCommandQueue() else { throw Failure.unavailable }
        queue = q
        let library = try device.makeLibrary(source: source, options: nil)
        guard let f = library.makeFunction(name: "auction") else { throw Failure.unavailable }
        stage = try device.makeComputePipelineState(function: f)
        guard stage.staticThreadgroupMemoryLength <= device.maxThreadgroupMemoryLength
            else { throw Failure.unavailable }
        buffers = try [size*size, size, size, 1, 2].map {
            guard let b = device.makeBuffer(length: $0*4, options: .storageModeShared)
                else { throw Failure.unavailable }
            return b
        }
    }

    func solve(_ cost: [Double], levels: Int? = nil) throws -> Answer {
        guard cost.count == n*n else { throw Failure.invalid }
        let start = now()
        let input = buffers[0].contents().assumingMemoryBound(to: UInt32.self)
        let prices = buffers[1].contents().assumingMemoryBound(to: UInt32.self)
        let jobs = buffers[2].contents().assumingMemoryBound(to: Int32.self)
        for i in cost.indices {
            guard (0.0...1.0).contains(cost[i]) else { throw Failure.invalid }
            input[i] = UInt32((cost[i]*scale).rounded())
        }
        let spacing = levels.map { Int(scale) / $0 } ?? 1
        // Each bid leaves a regret of at most 2^lastShift. Keep total
        // regret strictly below the distance between two possible costs.
        var lastShift = 0
        while lastShift < 24 && n * (1 << (lastShift + 1)) < spacing {
            lastShift += 1
        }
        let parameters = buffers[4].contents().assumingMemoryBound(to: UInt32.self)
        parameters[0] = UInt32(n)
        parameters[1] = UInt32(lastShift)
        guard let cmd = queue.makeCommandBuffer(),
              let encoder = cmd.makeComputeCommandEncoder() else { throw Failure.unavailable }
        for (i,b) in buffers.enumerated() { encoder.setBuffer(b, offset: 0, index: i) }
        encoder.setComputePipelineState(stage)
        let width = stage.threadExecutionWidth
        let threads = min(1024,stage.maxTotalThreadsPerThreadgroup) / width * width
        guard threads > 0 else { throw Failure.unavailable }
        encoder.dispatchThreadgroups(MTLSize(width: 1, height: 1, depth: 1),
              threadsPerThreadgroup: MTLSize(width: threads, height: 1, depth: 1))
        encoder.endEncoding()
        cmd.commit()
        cmd.waitUntilCompleted()
        if let error = cmd.error { throw error }
        let rounds = Int(buffers[3].contents().load(as: UInt32.self))
        guard rounds < 8192 else { throw Failure.incomplete }
        let seconds = now() - start
        if levels != nil {
            try roundPrices(prices, jobs, input, n, spacing)
        }
        var seen = Set<Int>()
        var primal = 0.0, dual = 0.0
        for i in 0..<n {
            guard prices[i] < 0xe0000000 else { throw Failure.overflow }
            let j = Int(jobs[i])
            guard (0..<n).contains(j), seen.insert(j).inserted else { throw Failure.invalid }
            primal += cost[i*n+j]
            var cheapest = Double.infinity
            for k in 0..<n { cheapest = min(cheapest, cost[i*n+k] + Double(prices[k])/scale) }
            dual += cheapest - Double(prices[j])/scale
        }
        let gap = primal - dual
        if levels != nil {
            // The input, rounded prices and both sums are exactly representable.
            guard gap == 0 else { throw Failure.invalid }
        } else {
            guard gap >= -1e-10, gap <= 1e-4 else { throw Failure.invalid }
        }
        let audit = now() - start - seconds
        return Answer(rounds: rounds, solve: seconds, audit: audit, objective: primal, gap: gap)
    }
}

// Read the same integer price matrices as the Rust assignment harness.
// Conversion to dyadic doubles is exact and outside the measured interval.
func readCosts(_ record: Slice<UnsafeRawBufferPointer>, size n: Int) throws -> ([Double], Double, Int) {
    var cursor = record.startIndex
    func next() throws -> Int? {
        while cursor < record.endIndex && [9, 13, 32].contains(record[cursor]) {
            cursor += 1
        }
        guard cursor < record.endIndex else { return nil }
        var value = 0
        while cursor < record.endIndex {
            let byte = record[cursor]
            if byte == 9 || byte == 13 || byte == 32 { break }
            guard (48...57).contains(byte), value <= 65536 * n else { throw Failure.invalid }
            value = value * 10 + Int(byte - 48)
            cursor += 1
        }
        return value
    }

    guard let scale = try next(), scale == 32 || scale == 65536,
          let optimum = try next(), (n...scale * n).contains(optimum) else {
        throw Failure.invalid
    }
    var cost = [Double]()
    cost.reserveCapacity(n * n)
    while let v = try next() {
        guard (1...scale).contains(v), cost.count < n * n else { throw Failure.invalid }
        cost.append(Double(v) / Double(scale))
    }
    guard cost.count == n * n else { throw Failure.invalid }
    return (cost, Double(optimum) / Double(scale), scale)
}

func updates(_ args: [String]) throws -> Bool {
    let sessionOnly = args.last == "--session-only"
    guard args.count == (sessionOnly ? 7 : 6), args[0] == "--size",
          let n = Int(args[1]), (2...768).contains(n),
          args[2] == "--pairs", let pairs = Int(args[3]), pairs > 0, args[4] == "--cost-file"
    else { throw Failure.invalid }
    let data = try Data(contentsOf: URL(fileURLWithPath: args[5]), options: .mappedIfSafe)
    return try data.withUnsafeBytes { bytes in
        try runBatch(bytes, n: n, pairs: pairs, sessionOnly: sessionOnly)
    }
}

func runBatch(_ data: UnsafeRawBufferPointer, n: Int, pairs: Int, sessionOnly: Bool) throws -> Bool {
    let lines = data.split(separator: 10, omittingEmptySubsequences: false)
    guard lines.count >= pairs else { throw Failure.invalid }
    var cached: Auction?
    var passed = true
    print("size\tround\tmode\tsetup_s\trounds\tsolve_s\taudit_s\tobjective\tgap\ttotal_s\tobjective_error\tchecked\tstatus")
    for i in 0..<pairs {
        let (cost, optimum, levels) = try readCosts(lines[i], size: n)
        let modes = sessionOnly ? [true] : [i % 2 == 1, i % 2 == 0]
        for reuse in modes {
            let mode = reuse ? "session" : "cold"
            let start = now()
            do {
                let solver: Auction
                if reuse, let existing = cached {
                    solver = existing
                } else {
                    guard let device = MTLCreateSystemDefaultDevice() else { throw Failure.unavailable }
                    solver = try Auction(device, size: n)
                    if reuse { cached = solver }
                }
                let setup = now() - start
                let answer = try solver.solve(cost, levels: levels)
                let total = now() - start
                let error = abs(answer.objective - optimum)
                let checked = error == 0 && total <= 3
                let status = total > 3 ? "TimeLimit" : (checked ? "Optimal" : "Rejected")
                print("\(n)\t\(i)\t\(mode)\t\(setup)\t\(answer.fields)\t\(total)\t\(error)\t\(checked)\t\(status)")
                passed = passed && checked
            } catch {
                print("\(n)\t\(i)\t\(mode)\t\t\t\t\t\t\t\(now() - start)\t\tfalse\t\(error)")
                passed = false
            }
        }
    }
    return passed
}

if CommandLine.arguments.dropFirst().first == "--updates" {
    do {
        exit(try updates(Array(CommandLine.arguments.dropFirst(2))) ? 0 : 1)
    } catch {
        FileHandle.standardError.write(Data("invalid assignment input (\(error))\n".utf8))
        exit(2)
    }
}

let sizes: [Int]
if let argument = CommandLine.arguments.dropFirst().first {
    guard let size = Int(argument), (2...768).contains(size) else { throw Failure.invalid }
    sizes = [size]
} else {
    sizes = [64, 256, 257, 708, 768]
}
let deviceStart = now()
guard let device = MTLCreateSystemDefaultDevice() else { throw Failure.unavailable }
print("# \(device.name) device_s=\(now() - deviceStart)")
print("size\tcase\ttrial\tsetup_s\trounds\tsolve_s\taudit_s\tobjective\tgap")
var failures = 0
for n in sizes {
    let start = now()
    let solver = try Auction(device, size: n)
    let setup = now() - start
    for (trial, label) in ["1","1","1","1","1","7","42","97","999","30831",
                            "ties","crowded","cycle"].enumerated() {
        var state = UInt64(label) ?? 0
        let cost = (0..<(n*n)).map { i -> Double in
            switch label {
            case "ties": return 0
            case "crowded": return i % n == 0 ? 0 : 1
            case "cycle":
                if i % n == i / n { return 1e-6 }
                return i % n == (i / n + 1) % n ? 0 : 1
            default:
                state = state &* 6364136223846793005 &+ 1442695040888963407
                return Double(state >> 11) / Double(1 << 53)
            }
        }
        do {
            let result = try solver.solve(cost)
            print("\(n)\t\(label)\t\(trial)\t\(trial == 0 ? setup : 0)\t\(result.fields)")
        } catch {
            print("# failed size \(n) case \(label) trial \(trial) error \(error)")
            failures += 1
        }
    }
}
if failures != 0 { exit(1) }
