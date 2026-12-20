# Keep differentiable sparse layer patterns fixed

P1 · Correctness · S · Low risk · No dependencies · Base `4882d6a` plus local solver changes, 2026-12-20

## Why and current state

`python/jkopt/qp_layer.py:137-140` promises fixed sparsity. Lines 157-180
use `np.ascontiguousarray(..., dtype=np.int64)` four times. That can alias
CPU arrays or tensors and truncate fractional indices. The forward pass
reuses those buffers at lines 203-206. `python/jkopt/solver.py:51-57`
already checks rank and rejects boolean and noninteger types before casting.

## Scope and Git

Only `python/jkopt/qp_layer.py` and `python/tests/test_qp_layer.py`.
Use the repository PyTorch layer guidance and existing InvalidProblemError
convention. Keep numeric values and their gradient paths untouched. No GPU,
native extension, dependency or optimizer changes. Preserve unrelated work.
Do not commit or publish.

## Steps and tests

1. Use `python/tests/test_qp_layer.py:18-42` as the unittest pattern.
   Add cases for each A and Q pointer and column array. Construct with
   contiguous int64 NumPy and CPU torch inputs. Mutate the originals after
   construction, then check index arrays, solutions and gradients. Include
   boolean, fractional and rank-two indices and a valid integer list.
   Run `mise run check-python` and confirm new tests expose aliasing or
   acceptance of invalid inputs in the rebuilt wheel.
2. Extract detached CPU arrays only for index tensors. Reuse the solver
   integer validator and make one independent owned snapshot per pattern
   at construction. Preserve missing Q and legal empty inputs. Do not copy
   patterns per forward call. Run `mise run check-python` again. Expect
   all direct-enabled layer tests to execute and pass without skips.
3. Run `mise run check` and `git diff --check`. Expect exit zero. Recheck
   the existing float64 example's solution [1, 1] and gradient [−0.5, −0.25].

## Done and stop conditions

- [ ] All four inputs reject invalid dtypes before coercion.
- [ ] Caller mutations cannot change forward or backward results. Record
      passing wheel tests and update `plans/README.md`.

Stop if the wheel lacks direct support, the import introduces a cycle, or
documented input compatibility requires a separate policy decision.
Keep the ownership rule in the constructor docstring and tests.
