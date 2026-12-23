"""Cross-link the five non-host release CLIs from Blood IR on Apple Silicon."""

import concurrent.futures
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile

import ziglang
from llvmlite import binding as llvm


ROOT = Path(__file__).resolve().parents[2]
ZIG = Path(ziglang.__path__[0])
OUT = ROOT / ".cache/blood-port/cross"
TARGETS = {
    "x86_64-apple-darwin": "x86_64-apple-macosx15.0",
    "x86_64-unknown-linux-gnu": "x86_64-linux-gnu.2.31",
    "aarch64-unknown-linux-gnu": "aarch64-linux-gnu.2.31",
    "x86_64-pc-windows-msvc": "x86_64-windows-gnu",
    "aarch64-pc-windows-msvc": "aarch64-windows-gnu",
}


def run(*args):
    subprocess.run(args, cwd=ROOT / "blood", check=True)


def intel_mac(files, sources, target, binary):
    # Mach-O subtraction relocations can reference symbols in other shards.
    # Merge them before generating code so all references are local.
    module = llvm.parse_assembly(files[0].read_text())
    for shard in files[1:]:
        module.link_in(llvm.parse_assembly(shard.read_text()))
    module.verify()
    llvm.initialize_all_targets()
    llvm.initialize_all_asmprinters()
    module.triple = target
    machine = llvm.Target.from_triple(target).create_target_machine(
        cpu="haswell", opt=3, reloc="pic", codemodel="small"
    )
    module.data_layout = str(machine.target_data)
    pipeline = llvm.create_pass_builder(machine, llvm.PipelineTuningOptions(speed_level=3))
    pipeline.getModulePassManager().run(module, pipeline)
    module.verify()
    obj = files[0].parent / "merged.o"
    obj.write_bytes(machine.emit_object(module))
    run("/usr/bin/clang", "-O3", "-march=x86-64-v3", "-ffp-contract=off",
        f"--target={target}", obj, *sources, "-lm", "-o", binary)


def build(triple, target, stage):
    ir = stage / "ir"
    run("blood", "build", "--release", "--emit", "ir", "--target", triple, "-o", ir)
    files = sorted(ir.glob("*.ll"))
    sources = sorted((ir / "native").rglob("*.c"))
    if not files or not sources:
        raise RuntimeError(f"No native sources or IR for {triple}")
    windows = "windows" in target
    binary = stage / ("jkopt.exe" if windows else "jkopt")
    if "apple" in target:
        intel_mac(files, sources, target, binary)
    else:
        cpu = triple.split("-")[0]
        codegen = f"{cpu}-w64-windows-gnu" if windows else triple

        def compile_ir(source):
            obj = source.with_suffix(".o")
            run("/usr/bin/clang", "-O3", "-Wno-override-module", "-ffp-contract=off",
                f"--target={codegen}", *([] if windows else ["-fPIC"]), "-c", source, "-o", obj)
            return obj

        with concurrent.futures.ThreadPoolExecutor(2) as pool:
            objects = list(pool.map(compile_ir, files))
        # Rosetta on Linux rejects a writable ELF segment with zero file
        # bytes. Keep initialized C globals in .data even when they are zero.
        flags = ["-fPIC", "-pie", "-fno-zero-initialized-in-bss", "-lm", "-ldl", "-lpthread"]
        if windows:
            # Import the Windows address-based synchronization functions
            # used by Blood's scheduler from the MinGW API set.
            defs = ZIG / "lib/libc/mingw/lib-common/api-ms-win-core-synch-l1-2-0.def"
            sync = stage / "sync.lib"
            machine = "arm64" if cpu == "aarch64" else "i386:x86-64"
            run(ZIG / "zig", "dlltool", "-m", machine, "-d", defs, "-l", sync)
            flags = [sync, "-lws2_32", "-lbcrypt", "-ladvapi32", "-luserenv"]
        run(ZIG / "zig", "cc", "-target", target, "-std=c17", "-O3", "-o", binary,
            *objects, *sources, *flags)
    dest = OUT / triple
    dest.mkdir(exist_ok=True)
    artifact = dest / binary.name
    shutil.move(binary, artifact)
    run("file", artifact)


if __name__ == "__main__":
    if (platform.system(), platform.machine()) != ("Darwin", "arm64"):
        raise SystemExit("Run this cross-link check from macOS arm64")
    OUT.mkdir(parents=True, exist_ok=True)
    for triple, target in TARGETS.items():
        with tempfile.TemporaryDirectory(dir=OUT) as directory:
            build(triple, target, Path(directory))
