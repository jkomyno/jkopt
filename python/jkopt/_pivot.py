"""Small dense CUDA working sets. Imported lazily on NVIDIA hosts with Triton."""

import triton
import triton.language as tl


@triton.jit
def _choose(value, active, required, upper, threshold):
    # Visit unrestricted rows first, then the largest sign or slack violation.
    violation = tl.where(active, value, tl.where(value < -threshold, -value, 0.0))
    score = tl.where(required & ~active, float("inf"), tl.where(upper, violation, 0.0))
    return tl.max(score, axis=0, return_indices=True)


@triton.jit
def pivot_kernel(
    Normal,
    Rhs,
    Upper,
    Threshold,
    Working,
    Dual,
    Active,
    Failed,
    M: tl.constexpr,
    BLOCK: tl.constexpr,
    ADJOINT: tl.constexpr,
):
    # One program per sample. The tableau represents v = value - table @ u.
    # (v_i, u_i) is (slack_i, z_i) off the working set and (z_i, slack_i)
    # on it. Setting u = 0 gives the current restricted solution.
    sample = tl.program_id(0)
    i = tl.arange(0, BLOCK)
    valid = i < M
    offset = sample * M + i
    table = tl.load(
        Normal + i[:, None] * M + i[None, :],
        mask=valid[:, None] & valid[None, :],
        other=0.0,
    )
    value = tl.load(Rhs + offset, mask=valid, other=0.0)
    active = tl.full((BLOCK,), False, tl.int1)
    if ADJOINT:
        required = tl.load(Working + offset, mask=valid, other=0).to(tl.int1)
        upper = tl.full((BLOCK,), False, tl.int1)
        threshold = tl.full((BLOCK,), 0.0, tl.float64)
    else:
        upper = tl.load(Upper + i, mask=valid, other=0).to(tl.int1)
        required = valid & ~upper
        threshold = tl.load(Threshold + offset, mask=valid, other=0.0)

    score, pivot = _choose(value, active, required, upper, threshold)
    failed = tl.full((), False, tl.int1)
    for step in range(2 * M + 4):
        if (score > 0) & ~failed:
            pick = i == pivot
            col = tl.sum(tl.where(pick[None, :], table, 0.0), axis=1)
            row = tl.sum(tl.where(pick[:, None], table, 0.0), axis=0)
            diag = tl.sum(tl.where(pick, col, 0.0), axis=0)
            # Swap u_p and v_p by solving the pivot equation and substituting
            # it in all rows. This rank-one update also handles bound releases.
            safe = diag > 1.0e-12
            unit = pick.to(tl.float64)
            delta = (col - unit) / tl.where(safe, diag, 1.0)
            value = value - delta * tl.sum(tl.where(pick, value, 0.0), axis=0)
            table = table - delta[:, None] * (row + unit)[None, :]
            active = active ^ pick
            score, pivot = _choose(value, active, required, upper, threshold)
            # Stop and request a retry on a dependent or tiny pivot.
            failed = ~safe

    tl.store(Dual + offset, tl.where(active, value, 0.0), mask=valid)
    tl.store(Active + offset, active, mask=valid)
    tl.store(Failed + sample, failed | (score > 0))
