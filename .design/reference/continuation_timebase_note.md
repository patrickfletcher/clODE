# Time across solves

Use this contract when changing how a solver starts, stops or hands off state. Keep the [user guide](../../docs/continuation.md) and [regressions](../../test/test_simulation_contracts.py) in sync with the implementation.

## What continues

The public `t_span` supplies a **duration**. Each work-item starts at its own absolute `t0[i]`. The solver accumulates elapsed time with compensation and writes the attained absolute endpoint to `tf[i]`. A fixed step may overshoot. An event or a work limit can end a member early.

| Operation | Effect on the next solve |
| --- | --- |
| Default `update_x0=True` on `transient()`, `features()` or `trajectory()` | Perform both shifts below. Every member gets another window, including members that stopped early. |
| `shift_x0()` | Promote `xf` to `x0` on the device. Defer the host copy until it is needed. |
| `shift_tspan()` | Copy each `tf` to `t0` and advance the nominal window by its duration. |
| `update_x0=False` | Skip both shifts. The call can still advance controller, observer and random number state. |
| `set_tspan((a, b))` | Reset every clock to `a`, invalidate the result and keep the current initial state, including any pending device transfer. |
| `set_ensemble(...)` | Submit problem data and reset member clocks to the nominal start. Even changing parameters can change the time origin for a member that stopped early. |

Both shifts require a valid result. Check validity **before** changing a window or copying buffers. Fetching is optional. The [simulator](../../clode/simulation/base.py) manages [state and caches](../../clode/simulation/_state.py). The [executor](../../clode/_opencl/executors.py) performs the transfers.

## How to interpret an endpoint

- [Stop precedence](../../clode/kernels/clODE_solver_status.cl) preserves a failure or a reached end first, then checks terminal event, step limit and output capacity in order. A final step can reach both the time and event targets. Inspect event counts as well as status.
- [Feature integration](../../clode/kernels/features.cl) stops on an accepted step. An interpolated event time can be earlier than `tf`. Persistent observers combine the solver's elapsed time with their offset at the start of the window. Reinitializing begins a new observation.
- [Trajectory storage](../../clode/kernels/trajectory.cl) includes the initial point. A capacity stop leaves the member at its last saved point. Other stops may fall between scheduled samples. `nout` counts steps afresh on every call.
- Adaptive methods retain the next proposed `dt` separately from the last accepted width. Changing only `t_span` preserves this proposal. Stochastic continuation also needs the random stream, spare normal and any prepared Wiener value.

## Evidence and limits

[Simulation contracts](../../test/test_simulation_contracts.py) cover manual shifts, reset and fixed-step overshoot. [Executor tests](../../test/test_opencl_executors.py) check invalidation and step size. Compare [capacity stops](../../test/core_numerics/test_trajectory.py), [summary accumulation](../../test/core_numerics/test_features_summary.py), [threshold events](../../test/test_features.py) and [seeded stochastic continuation](../../test/core_numerics/test_stochastic.py) on their tested schedules.

An extra window can advance a member that already met its scientific goal. [Finishing a single run across launches](chunked_execution_audit.md) requires a separate policy.
