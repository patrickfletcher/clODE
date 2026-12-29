# Architecture and current capabilities

clODE solves independent initial value problems on one OpenCL device per simulator. Python resolves the problem, method and requested measurements. PyOpenCL builds and dispatches specialized kernels. One work-item advances one member. The [distribution](../pyproject.toml) includes the OpenCL sources and requires Python 3.11 or later. A working [OpenCL runtime](../docs/install.md) is also required.

## Choose a solve

| Need | Public entry point | Check |
| --- | --- | --- |
| Advance state without a trace | [Simulator](../clode/simulation/base.py) · `transient()` | [Endpoints and continuation](../test/core_numerics/test_transient.py) |
| Save sampled states, slopes and auxiliary values | [TrajectorySimulator](../clode/simulation/trajectory.py) · `trajectory()` | [Per-member storage and stops](../test/core_numerics/test_trajectory.py) |
| Compute reductions or detect events on the device | [FeatureSimulator](../clode/simulation/features.py) · `features()` | [Measurements](../test/test_features.py) |

Each path has its own integration loop. A trajectory call after a feature run starts another solve. See [continuation](reference/continuation.md) before trying to reproduce an observed event. Combined capture and selected trace channels are [proposed work](plans/unified-solver.md).

## Follow a problem through the package

| Stage | Owner and responsibility |
| --- | --- |
| Define the model | [Problem](../clode/problem/) accepts [translated Python](../clode/problem/python.py), raw OpenCL with model metadata or a [line-oriented XPP subset](../clode/problem/xpp.py). |
| Form the ensemble | [InitialValueProblem](../clode/problem/ivp.py) owns named inputs, member rows and the remembered shape. Simulator setters delegate to it. Broadcasting, repeats and explicit rows must preserve [member identity](reference/opencl.md#member-indexing-and-device-layout). |
| Choose the method | [Stepper definitions](../clode/simulation/_stepper_definitions.py) provide Euler, Heun, RK4, adaptive BS23 and Dormand–Prince, and stochastic Euler. All are explicit. The [adaptive wrapper](../clode/kernels/steppers/adaptive_explicit_step.clh) handles retries and limits. See [solver arithmetic](reference/numerics.md). |
| Request outputs | [Simulation settings](../clode/simulation/params.py) separate integration controls from trajectory storage. [Observers](../clode/observers/) resolve [measurements and retention](reference/observers.md). Changing storage can affect when a member stops. |
| Choose a device | [Runtime](../clode/runtime/) exposes queries, selection and logging. Check [driver advisories](../docs/install.md#known-runtime-issues) when comparing results. |
| Build and dispatch | [Build specifications](../clode/_opencl/models.py) describe specialization. [Source assembly](../clode/_opencl/source_builder.py), caching, allocation and dispatch belong in [OpenCL support](../clode/_opencl/). [Kernels](../clode/kernels/) implement the solve and observer rules. |
| Return results | [Simulation](../clode/simulation/) orchestrates the calls and caches downloads. [Results](../clode/simulation/results.py) expose retained values. See [valid output regions](reference/opencl.md#output-validity-and-readback). |

## State and invalidation

[SolverState](../clode/simulation/_state.py) tracks the requested window, time, step size, diagnostics and pending synchronization of the initial state. [Executors](../clode/_opencl/executors.py) own device transfers. Host copies can lag the device.

- Distinguish a new build, a new allocation and an invalid result. Changing a runtime value can invalidate results without changing compiled source. Check each consequence separately.
- A download must match the solve and schema that produced it. Invalidate caches when inputs change. Verify that deferred reads still refer to a valid result. [Observer initialization](reference/observers.md#initialization-and-history) has a separate lifetime.
- Preserve any pending download of a promoted initial state. Check the [handoff rules](reference/continuation.md#what-continues) and [effect of output settings](reference/continuation.md#step-size-and-stored-results) before clearing solver state. Solver progress, event counts and stored samples can all differ.

Compare [executor lifetime tests](../test/test_opencl_executors.py) with [public contracts](../test/test_simulation_contracts.py) for both eager and deferred reads.

## Compatibility

We plan to [remove the old adapters](api.md#adapters-to-remove) in one release. The rules below apply until then.

Use [top-level imports](../clode/__init__.py) and the [public API](../docs/api_reference.md) in new examples. Keep the three simulator entry points and existing flat re-exports working during internal moves. These include `clode.solver`, `clode.features`, `clode.trajectory`, `clode.types`, `clode.function_converter`, `clode.xpp_parser` and `clode.opencl_builtins`. Check accepted inputs, defaults, names and shapes with existing users. A deprecation needs a supported replacement, migration guidance and tests.

- Prefer named `Observer` families, typed configurations and `SummaryObserverSelection`. Preserve `get_observer_configuration()` and `set_observer_configuration(...)` round trips.
- `ObserverParams`, `observer_*` keywords and `set_observer_parameters(...)` remain adapters. Equivalent inputs should resolve to the same request. Legacy fields such as `eps_dx` and `min_imi` do not define new detector behavior.
- `SolverParams` bundles integration and trajectory settings for callers. Keep separate internal controls for integration, trajectory retention, measurements and event storage.
- Kernel identifiers, header names, runtime structs and raw buffers are internal. Preserve the [reported fields](reference/observers.md#returned-fields) and their meaning when reorganizing them.
