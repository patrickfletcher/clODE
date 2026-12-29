# Open questions and experiments

[Current focus](roadmap.md#current-focus) · [Development direction](roadmap.md) · [Design criteria](principles.md)

These are options. Keep the rationale and any selected experiments in the roadmap. Use the [maintenance rules](MAINTENANCE.md#what-to-update) when a question is settled.

## Ensemble experiments

- [ ] Which [ensemble designs](roadmap.md#make-larger-studies-reproducible) need a common interface? Check paired rows, random samples, axes, seeds and IDs through selection and replay.
- [ ] Test absolute and event-triggered parameter switches, including forcing phase at a join.
- [ ] Which [completion, pause and batching policies](roadmap.md#finish-an-ensemble-run-across-launches) are worth exposing to callers?
- [ ] Check whether a named RNG state or alternative generator simplifies reproducibility across batches and seeded runs.

## Outputs and measurements

- [ ] What does [combined capture](roadmap.md#design-the-solve-around-the-result) need beyond selected fields? Treat requested output times and dense interpolation separately.
- [ ] Would [threshold selection](roadmap.md#selective-threshold-outputs) generalize to other observer families at a reasonable cost?
- [ ] Assess a read-only view of diagnostics, work counters and retained data. Define stable units and lifetimes before exposing additional state.
- [ ] Define auxiliary variables as triggers or measurement channels, including slope semantics. Explore user-defined observables after the built-in contracts are clear.
- [ ] Check whether the existing three-sample history is sufficient for quadratic threshold refinement. Review extremum polarity and flat turns.
- [ ] When do [neighborhood returns](../docs/observers.md#how-neighborhood-returns-are-timed) mark one cycle? Compare entry and exit times with a transverse section. Vary center placement, radius and step size on slow and fast segments. Check sampled versus interpolated centers, grazing and zero-range coordinates.
- [ ] Try full-state return pairs from directed crossings. Evaluate first passage, locking, Lyapunov exponents and other measurements against actual research needs.

## Numerical methods

- [ ] How do I, PI and PID controllers compare across [methods and low-storage implementations](roadmap.md#broaden-the-numerical-range) at matched accuracy?
- [ ] Specify handling of bounds, blow-up and nonfinite states and auxiliaries across methods. Test recovery and failure status.
- [ ] Which [stiff problems](roadmap.md#broaden-the-numerical-range) favor linearly implicit or fully implicit methods? Compare supplied and generated Jacobians and check residuals.
- [ ] Assess equilibrium finding, nullclines, stability and the boundary with external continuation tools.
- [ ] Test interpolation, rounding and mixed precision where a demonstrated error affects a result. Preserve [time and accumulation guarantees](reference/numerics.md#time-and-accumulation).

## Models and applications

- [ ] Characterize the supported XPP subset and treatment of configuration. Compare a grammar-based parser using real models. Check an XPP/AUTO handoff independently.
- [ ] Evaluate a shared expression representation and simplification for Python, OpenCL and XPP. Test missing SciPy conversions, generated derivatives and export paths separately.
- [ ] Check whether plotting recipes, interactive exploration and database clients can recover a selected run using the public API.

## Runtime and compatibility

- [ ] Check zero retained events and zero auxiliary variables independently on strict compilers. Verify sizes and offsets before changing observer layouts.
- [ ] Measure private state, register use and avoidable writes by observer, event capacity and trajectory selection. Test kernel specialization and shared helpers with explicit OpenCL address spaces.
- [ ] Profile [runtime options](reference/opencl.md) including pooling, mapped transfers, build caching, array operations, vectorization and work-group strategies. Require a measured bottleneck.
- [ ] Consider dedicated multi-device execution only with a workload and a result-ordering contract.
- [ ] Audit legacy imports, typed configuration, parameter adapters and typing after their replacements are clear. Document any deprecation path.

## Evidence and teaching

- [ ] Expand exact solutions, convergence and device-backed precision checks. Keep isolated signal fixtures where they disambiguate a detector.
- [ ] Check test selection, weak assertions and duplication. Include executor coverage, build invalidation, observer storage and compiled stepper behavior.
- [ ] Repair or retire [the sine example](../examples/observe_sine_curve.py). The absolute Schmitt detector rejects its slope thresholds. Before recommending it, choose explicit levels and check both transitions against the analytic signal.
- [ ] Align the [square sweep](../examples/spike_counting.py) with the [grid and validity checks](../docs/spike_counting.md).
- [ ] Identify installation friction and remaining compatibility clutter in guides. Connect chosen examples to numerical checks and [reproducible comparisons](reference/validation.md#evidence-for-a-paper).
- [ ] Verify source-distribution test usability, release guidance and citation metadata before making downstream claims.

## Inbox

Add a rough question here if its scope is unclear. Merge duplicates when assigning it a home.
