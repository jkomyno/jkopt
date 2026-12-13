#!/usr/bin/env sh
# Run from the repository root on arm64. See benchmarks/stress.md.
set -eu
binary=$(realpath target/aarch64-unknown-linux-musl/release/jkopt)
test -x "$binary"
printf 'name\tlimit_mib\tstatus\texit\tpeak_bytes\toom_kill\tsolve_s\n'

run_case() {
    name=$1
    limit=$2
    shift 2
    model=$PWD/.cache/benchmarks/stress/$name.mps
    test -f "$model"
    docker run --rm --network=none --pull=never --read-only --cpus=1 \
        --memory="${limit}m" --memory-swap="${limit}m" \
        -v "$binary:/jkopt:ro" -v "$model:/input.mps:ro" debian:12-slim sh -c '
        name=$1
        limit=$2
        shift 2
        out=$(timeout -k 1 20 /jkopt solve /input.mps --time-limit 1 --tolerance 1e-8 "$@")
        code=$?
        status=$(echo "$out" | awk "/^status/{print \$2}")
        took=$(echo "$out" | awk "/^time/{print \$2}")
        peak=$(cat /sys/fs/cgroup/memory.peak)
        oom=$(awk "/^oom_kill /{print \$2}" /sys/fs/cgroup/memory.events)
        if [ "$oom" -gt 0 ]; then status=OOM; fi
        if [ "$code" = 124 ]; then status=WallLimit; fi
        printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$name" "$limit" "${status:-Failed}" "$code" "$peak" "$oom" "${took:--}"
    ' sh "$name" "$limit" "$@"
}

run_case flugpl 128 --method milp --node-limit 100000
run_case enlight4 128 --method milp --node-limit 100000
for memory in 64 128 512; do
    run_case 16_n14 "$memory" --method pdhg
done
