"""Compile the actual jkopt pivot kernel for Hopper without a GPU or PyTorch."""

import sys
from pathlib import Path

import triton
from triton.backends.compiler import GPUTarget
from triton.compiler import ASTSource


def main():
    sys.path.insert(0, str(Path("python/jkopt").resolve()))
    from _pivot import pivot_kernel

    signature = dict(
        zip(
            pivot_kernel.arg_names,
            [
                "*fp64",
                "*fp64",
                "*i1",
                "*fp64",
                "*i1",
                "*fp64",
                "*i1",
                "*i1",
                "constexpr",
                "constexpr",
                "constexpr",
            ],
            strict=True,
        )
    )
    # Match the alignment specialization of the allocated CUDA buffers.
    attrs = {(i,): [["tt.divisibility", 16]] for i in range(8)}
    for m in (2, 8, 16, 17, 32, 33, 64):
        for adjoint in (False, True):
            constants = {"M": m, "BLOCK": triton.next_power_of_2(m), "ADJOINT": adjoint}
            src = ASTSource(
                pivot_kernel, signature=signature, constexprs=constants, attrs=attrs
            )
            module = triton.compile(
                src,
                target=GPUTarget("cuda", 90, 32),
                options={"num_warps": 4 if m > 16 else 1},
            )
            print(
                m,
                "adjoint" if adjoint else "forward",
                len(module.asm["cubin"]),
                "bytes",
            )


if __name__ == "__main__":
    main()
