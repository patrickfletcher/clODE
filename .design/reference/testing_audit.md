# Choosing evidence for a change

Use [test selection](../../test/README.md) to run checks. Start with a case that would fail if the claim were wrong.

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

Bundle definitions live in the [runner](../../tools/run_test_bundle.py). Verify collection when moving tests. A green bundle covers only the selected cases. For installed-package claims, run outside the checkout with the intended artifact and runtime.
