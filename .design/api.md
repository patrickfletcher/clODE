# API design

How we decide what a solve call looks like, what it returns and where settings live. The calls below are sketches. See [architecture](architecture.md#choose-a-solve) for what works today.

## Try every design on real uses

Write the call for each use before choosing. A design that makes one of these awkward needs a good reason.

| Use | What it needs |
| --- | --- |
| [Count spikes across a parameter grid](../docs/spike_counting.md) | Match each cell to its inputs, see why it stopped and compare the count with a trace. The trace may be chosen after seeing the map. |
| [Build a model database](plans/applications.md) from a high-dimensional sample | A compact row per model that survives filtering, sorting and batching. Every batch starts fresh. |
| [Stochastic runs](../docs/Ornstein-Uhlenbeck_process.md) | Features and trace from the same noise path, saved together or reproduced later |
| [Pulses and phase response](../examples/phase_response_curve.py) | Carry state and clock across a planned parameter change |
| [Interactive exploration](plans/applications.md) such as Gridtool | Fast repeat solves, one changed parameter, cancel. Often continues from the last state. |
| Basins, steady states and hysteresis | Sweep initial conditions, continue from the last state, stop on convergence |
| [A single trajectory](../docs/trajectory_simulation.md) or a check against SciPy | Keep the simple case simple. Output at requested times. |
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

**How it runs must not change the science.** Batching, chunking and background copies should give the same members, events and samples as one plain run. Compare adaptive runs within tolerance, because a chunk boundary can change the steps. Anything that breaks this rule belongs in another row or in [known issues](known-issues.md).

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

All three could use the same [kernel design](plans/unified-solver.md). In each one a trace is saved only for the members you name.

The choice is open for discussion with users. The kernel work can start before it is made.

## Decisions

Move a row to **Settled** once it is agreed. Changes to defaults, event meaning or output shapes need agreement from the maintainers and affected users.

### Open

| Question | Today | Suggested answer | What waits on it |
| --- | --- | --- | --- |
| Which call requests several outputs? | Three calls, each a separate solve | Write A, B and C for the uses above, then choose | One solver |
| What does a solve return? | A different type for each call. Status and time come from getters. | One result with the outputs, status, time reached and member IDs | New API release |
| Where do method-specific settings go? | Nowhere. `SolverParams` is one fixed list. | A small settings object that belongs to the method | New API release, new methods |
| Does a new ensemble start fresh or continue? | New parameters keep the last state unless you also pass variables | Keep the default and add an explicit choice, such as `start="initial"` or `start="last"` | Applications |
| Should clODE describe named ranges? | Each application builds its own table of defaults and bounds | Try it in the [example scripts](plans/applications.md#first-steps) first. Add it if they use the same one. | |
| Where do Jacobians come from? | Not supported | A function from the user, or from an existing differentiation package | Stiff methods |
| How do callers identify members? | Position in the ensemble | Position by default, with optional IDs that survive filtering and batching | Applications, noise replay |
| What if members stop unexpectedly? | Silent unless you call `get_status()` | One warning per solve with counts by reason. Reaching an event goal is not a warning. | |
| How much trace storage by default? | 1,000,000 samples per member | Size it from the time span for fixed steps. Use a memory budget for adaptive steps. | |
| What are good default step limits? | `dtmax=0.5` and `max_steps=1,000,000`, whatever the model's time unit | Base `dtmax` on the time span. Warn when `max_steps` ends a run. | |
| What if a setting is given twice? | `SolverParams` silently wins | Raise an error. Otherwise a call beats the simulator, which beats the library default. | |
| What if a trace fills while measuring? | Can't happen yet | Keep measuring and mark the trace as cut short. Leave `trajectory()` as it is. | One solver |
| How is a time mean computed? | Every observer weights an accepted step by its end value, [a first-order rule](known-issues.md#time-means-use-the-end-of-each-step). | A trapezoid, a trapezoid corrected by the slopes (plain for aux and noisy models), or the mean as an [extra integrated state](reference/numerics.md#time-means-need-a-quadrature-rule). Compare them on a transient. | Measurements, results |
| Is an event goal a total or per call? | The goal compares with the running count, so [a goal passed during one call is never reached again](known-issues.md#an-event-goal-works-once). | Make it per call when a run is split in pieces, with an explicit total for one call. Stop on `>=`. | Long runs in pieces, new kernel design |
| Does `transient()` reset an observer? | No, so a later `features()` [continues old samples](known-issues.md#transient-between-features-calls-leaves-stale-event-history). | Reset the observer after a transient, or take `initialize_observer` from the call. | One solver |
| How do ensemble sizes and shapes combine? | The [rules are loose](known-issues.md#ensemble-rules-are-loose). | Write the [broadcasting rules](ideas.md#api-and-defaults) and validate before changing any state | Applications, batching |
| Are results arrays shared or copied? | Getters can return internal arrays, and [two simulators can share one problem object](known-issues.md#two-simulators-can-share-one-problem). | Return read-only views or copies, and copy the problem on construction. Compare with one result object per solve. | New API release |
| Does a measurement report its calibration? | A normalized observer computes levels from warmup but [exports no status](known-issues.md#normalized-calibration-status-is-invisible). | A per-member status and the time reached, beside the features | Measurements |
| What shape does a single-member result have? | A single member's `get_var_*` returns a 0-D value, `get_status()` returns shape `(1,)`, and `get_timestamps()` squeezes singleton axes. | One rule, such as always keeping the member axis | New API release |
| Do tolerances need a positive relative part? | `reltol = 0` switches [error control off](known-issues.md#adaptive-error-control-can-switch-off). | Check them in the solver's precision and reject unusable pairs. Or add an absolute-only branch. | |

### Settled

| Choice | What it protects |
| --- | --- |
| Remove the [old adapters](#adapters-to-remove) in one planned release, early on. Share the changes and a test branch with dependent projects first. | A simpler API |
| Until that release, existing calls and imports [keep working](architecture.md#compatibility). | Current scripts |
| Save traces only for chosen members. | Memory and speed at scale |
| Feature detection runs during the solve, on the device. | Measurements without storing full traces |
| Applications, including Gridtool, live in their own repositories. | A small core |
| A seed and member ID determine that member's noise. Ensemble size, batching, order and saved outputs don't. The [fix](known-issues.md#different-seeds-share-noise-paths) is still to come. | Noise replay, batching |
| Use established random number and sampling libraries instead of writing our own. | Statistical quality |

Later work can rely on these. To change one, say what would break.

## Adapters to remove

Check each one against our guides, examples, tests and dependent projects before the release. Write the replacement into the changelog.

| Old form | Use instead |
| --- | --- |
| Flat modules: `clode.solver`, `clode.features`, `clode.trajectory`, `clode.types`, `clode.function_converter`, `clode.xpp_parser`, `clode.opencl_builtins` | Imports from `clode` or its packages |
| `observer_*` keywords, `event_var` and `feature_var` on the simulator, `ObserverParams` | One configuration object for the chosen observer |
| `SolverParams` | Settings with [one home](#give-every-setting-one-home) each. The replacement still has to be designed. |
| `min_imi` and `eps_dx` | Nothing. They have no effect. |

Our own examples still use several of these, so update them in the same release.
