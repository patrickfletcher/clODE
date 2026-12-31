# API and defaults

**Goal.** Choose what a solve call looks like, what it returns and where settings live. Status is on the [roadmap](../roadmap.md#api-and-defaults). The calls below are sketches. See [architecture](../architecture.md#choose-a-solve) for what works today and [decisions](../decisions.md#open) for the choices still to make.

## Try every design on real uses

Write the call for each use before choosing. A design that makes one of these awkward needs a good reason.

| Use | What it needs |
| --- | --- |
| [Count spikes across a parameter grid](../../docs/spike_counting.md) | Match each cell to its inputs, see why it stopped and compare the count with a trace. The trace may be chosen after seeing the map. |
| [Build a model database](applications.md) from a high-dimensional sample | A compact row per model that survives filtering, sorting and batching. Every batch starts fresh. |
| [Stochastic runs](../../docs/Ornstein-Uhlenbeck_process.md) | Features and trace from the same noise path, saved together or reproduced later |
| [Pulses and phase response](../../examples/phase_response_curve.py) | Carry state and clock across a planned parameter change |
| [Interactive exploration](applications.md) such as Gridtool | Fast repeat solves, one changed parameter, cancel. Often continues from the last state. |
| Basins, steady states and hysteresis | Sweep initial conditions, continue from the last state, stop on convergence |
| [A single trajectory](../../docs/trajectory_simulation.md) or a check against SciPy | Keep the simple case simple. Output at requested times. |
| Long runs of any kind | See progress, cancel and keep the work already done |
| Figures and teaching | A few traces with their events and thresholds marked |

Add a use when it needs something these don't.

## Give every setting one home

| Question | Settings | Where they are today |
| --- | --- | --- |
| What am I solving? | Model, inputs, member IDs, seed | Constructor, `set_ensemble()` and `seed_rng()`. Members have no ID beyond their position. |
| How accurately? | Method, step size, tolerances | `stepper` and `SolverParams` |
| For how long? | Time span, event goal, safety limits | `t_span`, the observer's `max_event_count` and `max_steps` in `SolverParams` |
| What do I keep? | Features, trace variables, stride, which members | Simulator class, observer settings, and `max_store` and `nout` in `SolverParams` |
| How does it run? | Device, batch size, chunk length, background copies | Device selection only |

**How it runs must not change the science.** Batching, chunking and background copies should give the same members, events and samples as one plain run. Compare adaptive runs within tolerance, because a chunk boundary can change the steps. Anything that breaks this rule belongs in another row or in [known issues](../known-issues.md).

## Possible calls

```python
# A. Add a trace to today's call.
result = sim.features(trace="v")

# B. One call. Choose the outputs each time.
result = sim.solve(observer=spikes, trace="v")

# C. Choose when creating the simulator, as proposed in issue #45.
sim = clode.Simulator(..., observer=spikes, retain_trajectories=True)
```

| Option | For | To resolve |
| --- | --- | --- |
| **A** | Smallest change to existing scripts | What `features()` returns when a trace is included. It has no natural form for final state alone. |
| **B** | Covers final state, features, traces and combinations | What happens to observer history when the outputs change between calls |
| **C** | Short to explain | Changing the outputs means changing the simulator |

All three could use the same [kernel design](unified-solver.md). In each one a trace is saved only for the members you name.

The [choice is open](../decisions.md#one-call-for-several-outputs) for discussion with users.

## Adapters to remove

Check each one against our guides, examples, tests and dependent projects before the release. Write the replacement into the changelog.

| Old form | Use instead |
| --- | --- |
| Flat modules: `clode.solver`, `clode.features`, `clode.trajectory`, `clode.types`, `clode.function_converter`, `clode.xpp_parser`, `clode.opencl_builtins` | Imports from `clode` or its packages |
| `observer_*` keywords, `event_var` and `feature_var` on the simulator, `ObserverParams` | One configuration object for the chosen observer |
| `SolverParams` | Settings with [one home](#give-every-setting-one-home) each. The replacement still has to be designed. |
| `min_imi` and `eps_dx` | Nothing. They have no effect. |

Our own examples still use several of these, so update them in the same release.
