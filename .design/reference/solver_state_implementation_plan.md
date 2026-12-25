# Solver state and invalidation

Use the [time contract](continuation_timebase_note.md) for per-member `t0`, attained times and stop precedence. This note records ownership at the Python and device boundary.

## Where to check a change

### `clode/simulation/_state.py`

- `SolverState` owns the requested window, current continued time, current `dt`, attained `tf`, and the minimal sync marker needed for runtime-updated `x0` pullback.
- `TransientCache`, `FeatureCache`, and `TrajectoryCache` own fetched host arrays only.
- Feature and trajectory caches now carry an explicit `has_result` marker so stale device buffers are not silently re-downloaded after invalidation.

### `clode/simulation/base.py`

- IVP remains the sole semantic owner of next-solve problem data on the Python side.
- Simulator mutators now invalidate solver-owned results and subclass caches explicitly instead of relying on raw `_device_*` mirrors.
- `update_x0=True` now continues solver-owned time and marks IVP problem data for on-demand pullback rather than using `None`-only cache conventions.

### `clode/_opencl/executors.py` and `clode/_opencl/buffers.py`

- Executor-side host mirrors are grouped as transfer caches by concern rather than as ad hoc fields.
- Changing problem data or solver parameters resets per-item `dt` to the requested solver `dt`.
- `tspan`-only changes preserve continuation `dt` while invalidating prior `xf` and `tf` fetches.
- Trajectory and feature subclasses now keep their own transfer caches without retaining stale retired-buffer lists.

## Verified coverage

- `test/test_simulation_contracts.py` covers on-demand IVP sync plus stale-result invalidation.
- `test/test_opencl_executors.py` covers executor-side `dt` reset versus continuation-preserve semantics.
- `test/core_numerics/test_transient.py`, `test/core_numerics/test_features_summary.py`, and `test/core_numerics/test_stochastic.py` remain the continuation regression gate.

## Boundaries to preserve

- Device state is distributed among buffers. A future structure combining fields would require explicit alignment and indexing checks. The current buffers already provide per-member time, status, step count and last accepted width.
- A retrieved array is a snapshot. Invalidate stale results before any new download. Keep the pending initial-state transfer valid across a time reset.
- Count accepted steps in the solver. Count events in the observer. Account for rejected trials and right-hand-side calls separately if comparing solver work.
