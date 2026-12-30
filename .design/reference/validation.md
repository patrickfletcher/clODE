# Validating results and research claims

Start with a case that would fail if the claim were wrong. A good example makes the failure visible to a user. A small independent test makes it repeatable without generating a full figure.

## Choose a check

| Claim | Smallest useful comparison |
| --- | --- |
| An integrator is accurate | [Known solutions](../../test/core_numerics/test_transient.py) at **attained** time. Change the step or tolerance and check work as well as error. Test transients as well as endpoints. |
| The intended method compiled | [Step coefficients and stages](../../test/kernel_components/test_stepper_tableaux.py), plus a time-dependent problem that exposes wrong stage times. |
| A detector measures the intended quantity | A controlled signal for equality and ordering, distinct trigger and measurement channels, missing intervals and an independent expected event. See [localization](../../test/core_numerics/test_observer_localization.py). |
| Storage or caching is safe | [Poison unwritten slots](../../test/kernel_components/test_trajectory_storage.py), compare eager and deferred reads, reset inputs and reuse allocations. |
| Member identity survives a transfer | Compare a nonsquare grid with flat rows and distinct outcomes in [public contracts](../../test/test_simulation_contracts.py). Uniform success can hide a permutation. |
| A repeated run is reproducible | State the schedule, seed, device and precision. Compare [same-stream continuation](../../test/core_numerics/test_stochastic.py) separately from distributional agreement. |
| A performance improvement matters | Hold the scientific task and achieved accuracy fixed. Account for failures, setup, transfer and memory. Follow the [performance guide](../../docs/performance_notes.md). |

Use component checks to isolate arithmetic, layout and ordering. Keep public tests for the behavior a user relies on. Compatibility with an older implementation and agreement with an independent reference answer different questions. If a baseline changes, explain which scientific expectation changed and why.

See [test selection](../../test/README.md) for commands and the [runner](../../tools/run_test_bundle.py) for bundle definitions. Verify collection when moving tests. A passing bundle covers only the selected cases. For installed-package claims, run outside the checkout with the intended artifact and runtime. An unpacked source distribution can [collect with errors](../known-issues.md#examples-and-tests) because it lacks the test support files.

## Gaps in the tests

True of 0.10.0. Check each against the current tests before relying on it.

- **Measured orders.** In double precision the observed orders were 1.005 for Euler, 2.008 for Heun, 4.009 for RK4, 3.009 for Bogacki–Shampine and 5.002 for Dormand–Prince. No test pins Euler, Heun or Bogacki–Shampine.
- **Precision.** Few tests run in double precision. None does so for transient, trajectory, the event observers or XPP, which would have caught the [decimal literal](../known-issues.md#translated-models-can-compute-something-else) problem.
- **Ensemble against solo.** Grid, adaptive and observer runs matched solo solves when compared by hand, but no test pins this for the event observers or `TrajectorySimulator`.
- **Tolerances that hide errors.** `test_opencl_builtins.py` compares at `atol=1e-7`, which hid the `nextafter` and `ilogb` differences. The two RK4 summary tests compare with means of sampled endpoints and can't see the [mean rule](../known-issues.md#time-means-use-the-end-of-each-step). Some tests omit `get_status()`.
- **Fragile tests.** `test_aux_values.py` is weak and misnamed. Several tests use paths relative to the working directory.
- **Highest-value additions.**
  1. A mean against an exact integral, with order.
  2. `local_max` through every configuration route, with two distinct signals.
  3. Kernel offsets against host offsets for all seven observers.
  4. `transient()` between feature calls.
  5. The Schmitt gate against hysteresis.
  6. Zero accepted steps and NaN starts.
  7. Crossing-time order at a level with nonzero curvature.
  8. An event goal across continued calls.
  9. Host and device builtins at adjacent floats, `1/2` through both translators, a tolerance of zero, and a polar draw of zero.

## Evidence for a paper

Use this checklist when revising the [paper](../../paper/paper.md) or preparing a submission. Assess the evidence for each claim at the version being described.

- **Research need.** Show why a researcher would solve many independent initial value problems and measure events on the device. Cite actual scientific applications. Distinguish use of an earlier implementation from validation of the current package.
- **Comparison.** Identify the closest alternatives for the chosen workflow. Compare model input, ensemble construction, measurement rules and retained data. State which tasks require another tool, such as numerical continuation of solution branches.
- **Numerics.** Provide an independently checkable result, achieved accuracy, observation interval, precision, missing data and failure counts. State what an event or summary means and how it was checked.
- **Performance.** Follow the [measurement guide](../../docs/performance_notes.md). Include setup, transfer and storage where relevant. Report hardware, runtime, workload and variability. A script alone establishes no speed advantage.
- **Reproduction and credit.** Verify the tagged revision, installable artifact, documented runtime, examples, license, citation metadata, contributors and archival identifier at submission. Link the [release procedure](../../CONTRIBUTING.md#preparing-a-release). Keep evolving submission requirements with the journal. Check that `CITATION.cff`, `CODE_OF_CONDUCT.md` and the paper's pointers to tests and community guidelines exist.
- **Evidence by version.** The earlier C++ and MATLAB results of 2016 and 2017 don't validate the 0.10 PyOpenCL package. Keep them apart from current checks, and use the [measured orders](#gaps-in-the-tests) and cross-device agreement for the current version. On 0.10.0, adaptive ensemble members matched solo solves exactly and pinned-state results on the two devices agreed within rounding, when compared by hand.
- **Benchmarks.** A reproducible comparison covers CPU and GPU, single and double precision, and on-device observers against host post-processing, with transfer and compile time and failure rates. Check the examples and any figures in the paper against the [known issues](../known-issues.md#examples-and-tests) before citing them.
