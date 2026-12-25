# Open questions and experiments

[Current task](next_pr.md) · [Order and rationale](development_roadmap.md) · [Design criteria](reference/project_principles.md)

Group by the question a change should answer. Items here are options. Keep priorities in the roadmap and the immediate deliverable in the current task. When a question is settled, retain the answer where it is used and remove the item.

## Ensemble experiments

- [ ] Generate named grids, paired and repeated rows, random, Latin hypercube and low-discrepancy samples. Keep axes, seeds and IDs through selection and replay.
- [ ] Separate transient, calibration and observation windows. Test absolute and event-triggered switches, including forcing phase at a join.
- [ ] Compare [per-member completion, time chunks and capacity batches](reference/chunked_execution_audit.md). Decide how to resume work, report partial results and preserve random streams.
- [ ] Check whether a named RNG state or alternative generator simplifies reproducibility across batches and seeded runs.

## Outputs and measurements

- [ ] Compare a shared loop with specialized paths. Combine event capture, summaries, diagnostics and selected trace variables. Treat requested output times and dense interpolation separately.
- [ ] Test [threshold selection](reference/observer_readout_audit.md#selective-threshold-outputs) before extending it to other families. Check schema, storage and transfer savings.
- [ ] Assess a read-only view of diagnostics, work counters and retained data. Define stable units and lifetimes before exposing additional state.
- [ ] Define auxiliary variables as triggers or measurement channels, including slope semantics. Explore user-defined observables after the built-in contracts are clear.
- [ ] Check sampled versus interpolated neighborhood anchors, grazing and zero-range cases. Review extremum polarity and flat turns.
- [ ] Try full-state return pairs from directed crossings. Evaluate first passage, locking, Lyapunov exponents and other measurements against actual research needs.

## Numerical methods

- [ ] Compare stepper definitions, low-storage stage implementations and I, PI or PID controllers. Check actual work and achieved error.
- [ ] Specify handling of bounds, blow-up and nonfinite states and auxiliaries across methods. Test recovery and failure status.
- [ ] Check supplied and generated Jacobians, small linear solves, residuals and nonlinear convergence. Compare established linearly implicit and fully implicit methods for stiff problems.
- [ ] Assess equilibrium finding, nullclines, stability and the boundary with external continuation tools.
- [ ] Test interpolation, rounding and mixed precision where a demonstrated error affects a result. Preserve [time and accumulation guarantees](reference/single_precision_numerics_note.md).

## Models and applications

- [ ] Characterize the supported XPP subset and treatment of configuration. Compare a grammar-based parser using real models. Check an XPP/AUTO handoff independently.
- [ ] Evaluate a shared expression representation and simplification for Python, OpenCL and XPP. Test missing SciPy conversions, generated derivatives and export paths separately.
- [ ] Check whether plotting recipes, interactive exploration and database clients can recover a selected run using the public API.

## Runtime and compatibility

- [ ] Check zero retained events and zero auxiliary variables independently on strict compilers. Verify sizes and offsets before changing observer layouts.
- [ ] Measure private state, register use and avoidable writes by observer, event capacity and trajectory selection. Test kernel specialization and shared helpers with explicit OpenCL address spaces.
- [ ] Profile [runtime options](reference/pyopencl_leverage_audit.md) including pooling, mapped transfers, build caching, array operations, vectorization and work-group strategies. Require a measured bottleneck.
- [ ] Consider dedicated multi-device execution only with a workload and a result-ordering contract.
- [ ] Audit legacy imports, typed configuration, parameter adapters and typing after their replacements are clear. Document any deprecation path.

## Evidence and teaching

- [ ] Expand exact solutions, convergence and device-backed precision checks. Keep isolated signal fixtures where they disambiguate a detector.
- [ ] Check test selection, weak assertions and duplication. Include executor coverage, build invalidation, observer storage and compiled stepper behavior.
- [ ] Repair or retire [the sine example](../examples/observe_sine_curve.py). The absolute Schmitt detector rejects its slope thresholds. Before recommending it, choose explicit levels and check both transitions against the analytic signal. Align the [square sweep](../examples/spike_counting.py) with the [grid and validity checks](../docs/spike_counting.md).
- [ ] Identify installation friction and remaining compatibility clutter in guides. Connect chosen examples to numerical checks and [reproducible comparisons](reference/joss_audit.md).
- [ ] Verify source-distribution test usability, release guidance and citation metadata before making downstream claims.

## Inbox

Add a rough question here if its scope is unclear. Merge duplicates when assigning it a home.
