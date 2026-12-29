# Development roadmap

## Current focus

**Our main API priority is a unified solver.** We want to request features and trajectories from the same integration. Today these take [separate solves](architecture.md#choose-a-solve). That matters when we want to see the particular burst or noise realization that gave us a measurement.

Three uses of clODE guide the design.

| What we do | What we need from the API |
| --- | --- |
| [Count spikes across a parameter grid](../docs/spike_counting.md) and inspect a change in the pattern. | Find the exact parameter pair, see how the transient and measurement ended, and compare the counted events with voltage. A point chosen after seeing the map may need a new solve. |
| Sample a high-dimensional parameter space, build a model database and filter the feature table later. | Keep a compact row per model with its ID, measurements and diagnostics. Recover the inputs for a region of interest after sorting, filtering or running in batches. |
| Inspect an event in a [stochastic simulation](../docs/Ornstein-Uhlenbeck_process.md). | Save the trace alongside the measurements, or know exactly when a rerun reproduces the same random path. |

## Development direction

The following work can start in parallel. Keep the [existing calls and defaults](architecture.md#compatibility) working while comparing alternatives.

| Work | First contribution | Design question |
| --- | --- | --- |
| [Unified solver](#design-the-solve-around-the-result) | Prototype four output combinations with fixed-step RK4. | How much of the integration loop can we share at an acceptable cost? |
| [Run diagnostics](#inspect-a-run-and-adjust-the-limits) | Update the spike-counting script with the current getters. | Can we explain each blank cell and identify which limit to adjust? |
| [Model databases](#make-larger-studies-reproducible) | Filter a table and rerun selected rows. | Which identifiers and settings must accompany the measurements? |
| [Long runs](#finish-an-ensemble-run-across-launches) | Measure launch duration, peak memory and transfers. | Would shorter launches, smaller batches or streaming help most? |
| [Numerical methods](#broaden-the-numerical-range) | Compare controllers with the method held fixed. | How much work does each take at the same accuracy? |

## Design the solve around the result

For a spike map we might want counts for every member and voltage traces for just a few. For a database we may need only a few feature columns. Would it be simpler to add optional traces to `features()` or let one solve call accept separate requests for features and traces?

A shared Python API, a shared integration loop and the number of device launches are separate decisions. A normalized detector can still need a calibration pass.

**First internal prototype.** Try a common loop specialized for each request. Use RK4, a directed threshold and one named trace channel. Include a crossing between samples and a member that never crosses. Compare with the three existing kernels.

| Request | Compare with |
| --- | --- |
| Final state and diagnostics | [`transient()`](../clode/kernels/transient.cl), including the cost of the simplest path |
| Count and retain crossings | [`features()`](../clode/kernels/features.cl), including counts after retained slots fill |
| Save one trace channel | [`trajectory()`](../clode/kernels/trajectory.cl), including the initial sample, stride and valid length |
| Save crossings and the trace together | Both controls over the same steps. Recover the event time from the bracketing steps and check the state when the run stops. |

Check member order, attained time, stop reason, accepted steps and the next call. Compare build time, execution, memory, writes, readback and register use where available. If simple solves suffer, try sharing just the accepted-step and stop logic. Use the comparison to choose an implementation while keeping public syntax open.

**API decision.** When a trace fills, should the member stop, return a partial trace while measurement continues, or stream samples in pages? Check an event at a save point. Extend the comparison to stochastic Euler, persistent and normalized observers, and adaptive retries. Rejected steps must leave measurements and sampling untouched.

### Stochastic capture and replay

For traces chosen in advance, record both outputs from the same accepted steps. For a member chosen after filtering, test replay explicitly. The [current seed initialization](../clode/_opencl/executors.py) depends on ensemble size and row position. A seed alone cannot identify a path after rebatching.

Compare a full ensemble with a selected row, reordered rows and uneven batches. Hold the model, starting state, step schedule, precision and device fixed. Check samples and measurements against the same realization. Decide whether streams should follow stable member IDs and what information a caller would need to save. [Seeded repeated solves](../test/core_numerics/test_stochastic.py) cover a narrower case.

### Selective threshold outputs

A database may need only counts and interval statistics. Compare both [threshold detectors](reference/observers.md#returned-fields) with full output. Try omitting each group separately.

- Event counts, times and retained coordinates
- Period, amplitude and maxima summaries
- State and auxiliary reductions and slope extrema

Preserve internal counters and history even when a column is omitted. Check field names, order, shapes, build keys and persistent layout with zero, one and excess events, including across calls. Measure device storage and transfer savings before extending selection to other families.

## Inspect a run and adjust the limits

The [spike-counting script](../examples/spike_counting.py) plots a square grid without checking how each solve ended. Follow the [guide](../docs/spike_counting.md#interpret-the-plots) on a rectangular grid. Save the transient status before measuring. Summarize stop reasons and show a selected cell's inputs, time reached, event count and reason for exclusion.

An early stop at the requested event count can be a success. A member that reached the end of the window may still have too few events for an interval. Check a quiet cell, a complete interval and an exhausted step budget using event counts alongside [`get_status()` and `get_final_time()`](../clode/simulation/base.py). The [grid and stop tests](../test/test_simulation_contracts.py) cover the underlying diagnostics.

Two decisions can follow the script change.

- **Reporting.** Should a solve warn once about unexpected stops or leave reporting to an explicit summary? Compare interactive use with a batch job that collects affected rows. Leave scientific decisions about which measurements to use with the caller.
- **Defaults and overrides.** Today `get_solver_parameters()` reports [step and storage limits](../clode/simulation/params.py). [Observer settings](reference/observers.md) control event goals and retention. Decide which settings should persist on a simulator, which a caller can override for one solve and how to inspect the values actually used.

## Make larger studies reproducible

**First comparison.** Run a table of parameter combinations with repeated rows, once together and once in uneven batches. Keep a distinct ID for each sample. Filter and reorder the feature table, recover selected input rows by ID and reproduce their deterministic measurements. Check the same mapping for a [rectangular grid](reference/opencl.md#member-indexing-and-device-layout).

Use that example to decide what clODE should return and what the [database application](principles.md#library-boundaries) should store. Include model and run settings, sampling design, initial conditions and measurement definitions. Compare paired samples, grids, repeated settings, Latin hypercubes and low-discrepancy designs as needs arise.

Keep the experimental protocol explicit. Transient, calibration, observation and timed parameter changes have different effects on state and physical time. Check forcing phase across a parameter switch and across a pause in execution.

## Finish an ensemble run across launches

**Goal.** Run large ensembles for long times while keeping the workstation responsive and memory use bounded. Today [repeating a solve](reference/continuation.md) gives every member another window. The [executors](../clode/_opencl/executors.py) wait for the queue to finish. Start by measuring the longest wait, peak host and device memory, transfer time and total time on a representative run.

| Problem | First change to compare | What to check |
| --- | --- | --- |
| A long launch ties up the device | Return control between bounded chunks of work. Report progress and allow cancellation there. | Measure time to regain control and throughput. Expose partial results. Resume only pending members. |
| The ensemble exceeds device memory | Size batches from [actual allocations](../clode/_opencl/buffers.py). Reuse buffers. | Preserve [sample IDs](#make-larger-studies-reproducible), [random streams](#stochastic-capture-and-replay) and result order through a short final batch. |
| A long trace fills storage | Drain pages of samples while the observation continues. | Preserve stride and event history across page boundaries. Detect a page that cannot make progress. |
| Transfers leave the device idle | Compare serial copies with queued reads and writes using alternating buffers and explicit dependencies. | Verify [valid output ranges](reference/opencl.md#output-validity-and-readback) and buffer lifetimes. Measure actual overlap and its memory cost. |

Define completion before implementing resume. Use a deadline, a cumulative event goal with a finite search bound, or both. Preserve finished and failed members. Distinguish resumable pauses from hard limits. Handle overshoot, simultaneous event and time completion, cancellation and lack of progress.

Compare one aligned run with unequal chunks, including an event at a join, a quiet member and a failure. Preserve state, physical time, step proposal, random stream, observer history and sampling phase. With `nout=3`, eight steps split after step four should still save steps 0, 3 and 6. [Ordinary calls](../docs/continuation.md#trajectory-windows) restart the stride. Check adaptive accuracy against a reference because shortening a window can change the steps.

## Broaden the numerical range

Numerical work can proceed alongside the API work. Compare method definitions, low-storage implementations and step-size control. Check coefficients against established tableaux. Hold the method fixed when testing a controller and compare work and failures at [matched accuracy](reference/validation.md).

Stiff problems are a core goal. Test Jacobians and small linear solves before evaluating a linearly implicit stepper. A fully implicit path also needs nonlinear convergence and failure rules. Measure accuracy, failures and device cost on mixed ensembles.

## Extend analysis and exchange where needed

Use retained event states to explore return maps. Let repeated scientific needs guide new on-device measurements and later user-defined observers. Jacobians and residual solves could support equilibria, nullclines or stability studies, each with separate validation.

Build on the existing XPP subset with checked model import and exchange. Verify equations, defaults, units and trajectories before attempting a handoff for branch continuation. Use external applications to test whether a headless script can reproduce a selected result without private buffers.
