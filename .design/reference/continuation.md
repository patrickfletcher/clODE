# Time across solves

With default continuation, every member gets another window, including members that stopped early. The [user guide](../../docs/continuation.md) shows how to continue and reset a solve. [Finishing a single run across launches](../plans/long-runs.md) is a proposal.

## What continues

The difference between the endpoints of `t_span` supplies the **duration**. Each work-item starts at its own absolute `t0[i]`. The solver accumulates elapsed time with compensation and writes the attained absolute endpoint to `tf[i]`. A fixed step may overshoot. An event or a work limit can end a member early.

| Operation | Effect on the next solve |
| --- | --- |
| Default `update_x0=True` on `transient()`, `features()` or `trajectory()` | Perform both shifts below, even when results are fetched later. |
| `shift_x0()` | Promote `xf` to `x0` on the device. Defer the host copy until it is needed. |
| `shift_tspan()` | Copy each `tf` to `t0` and advance the nominal window by its duration. |
| `update_x0=False` | Skip both shifts. The call can still advance controller, observer and random number state. |
| `set_tspan((a, b))` | Reset every clock to `a`, invalidate the result and keep the current initial state, including any pending device transfer. |
| `set_ensemble(...)` | Submit problem data and reset member clocks to the nominal start. A parameter change can therefore change the time origin of an early-stopped member. |

Both shifts require a valid result. The [executor](../../clode/_opencl/executors.py) must check validity **before** changing a window or copying buffers. The [simulator](../../clode/simulation/base.py) can defer the host copy.

## Step size and stored results

Adaptive methods keep the next proposed `dt` separately from the last accepted width. Changing problem data or integration settings resets the device step size. Changing only `t_span` preserves the proposal while invalidating the previous result.

In [TrajectorySimulator](../../clode/simulation/trajectory.py), changing only `nout` or `max_store` invalidates the stored trace but preserves solver state, including the proposal and attained time. A stride change reuses the trajectory buffers. A capacity change discards them. Check [invalidation](../architecture.md#state-and-invalidation) at both layers.

Stochastic continuation also needs the random stream, spare normal and any prepared Wiener value. `TrajectorySimulator` preserves them through storage-only edits. `Simulator` and `FeatureSimulator` [clear the prepared increments and the proposal](../known-issues.md#editing-settings-between-noisy-windows-changes-the-noise-path) on a settings edit, after the generator has already advanced.

Fixed-step windows should be whole multiples of `dt` in binary. A decimal window length can take an extra step in each piece, as the [long-run plan](../plans/long-runs.md#decimal-windows) shows.

## How to interpret an endpoint

- [Stop precedence](../../clode/kernels/clODE_solver_status.cl) preserves a failure or a reached end first, then checks terminal event, step limit and output capacity in order. A final step can reach both the time and event targets. Inspect event counts as well as status.
- [Feature integration](../../clode/kernels/features.cl) stops on an accepted step. An interpolated event time can be earlier than `tf`. Persistent observers combine the solver's elapsed time with their offset at the start of the window. Reinitializing begins a new observation.
- [Trajectory storage](../../clode/kernels/trajectory.cl) includes the initial point. A capacity stop leaves the member at its last saved point. Other stops may fall between scheduled samples. [Sampling with `nout`](../../docs/continuation.md#trajectory-windows) counts steps afresh on every call.

## Evidence

[Simulation contracts](../../test/test_simulation_contracts.py) cover manual shifts, reset and fixed-step overshoot. [Executor tests](../../test/test_opencl_executors.py) check invalidation and step size. Compare [capacity stops](../../test/core_numerics/test_trajectory.py), [summary accumulation](../../test/core_numerics/test_features_summary.py), [threshold events](../../test/test_features.py) and [seeded stochastic continuation](../../test/core_numerics/test_stochastic.py) on their tested schedules.
