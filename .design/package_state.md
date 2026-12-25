# What clODE supports

clODE advances independent initial value problems on one OpenCL device per simulator. One work-item advances one member. Python defines the problem, method and requested measurements. PyOpenCL builds and dispatches specialized kernels. The [distribution](../pyproject.toml) requires Python 3.11 or later and includes the OpenCL sources. A working [OpenCL runtime](../docs/install.md) is also required.

## Choose a path

| Need | Public entry point | Where to verify the behavior |
| --- | --- | --- |
| Advance state without a saved trace | [Simulator](../clode/simulation/base.py) · `transient()` | [Endpoint and continuation tests](../test/core_numerics/test_transient.py) |
| Save sampled states, slopes and auxiliary values | [TrajectorySimulator](../clode/simulation/trajectory.py) · `trajectory()` | [Per-member storage and stops](../test/core_numerics/test_trajectory.py) |
| Compute reductions or detect events on the device | [FeatureSimulator](../clode/simulation/features.py) · `features()` | [Observer contracts](reference/observer_concept_audit.md) and [tests](../test/test_features.py) |

These paths have separate solve loops. Summary reductions can be selected. Event detectors have family-specific schemas. A separate trajectory call starts another solve. Simultaneous event capture and arbitrary selected trace channels are [proposals](development_roadmap.md#design-the-solve-around-the-result).

## Find the implementation

- [Problem definition](../clode/problem/) covers named variables and parameters, arrays, repeats and explicit rows. [Python translation](../clode/problem/python.py), raw OpenCL and a [line-oriented XPP subset](../clode/problem/xpp.py) supply model code. Raw OpenCL requires metadata. Keep [member order](reference/pyopencl_leverage_audit.md#member-indexing-and-device-layout) consistent from input through readback.
- [Built-in methods](../clode/simulation/_stepper_definitions.py) are Euler, Heun, RK4, adaptive BS23 and Dormand–Prince, and stochastic Euler. All are explicit. Check the [adaptive wrapper](../clode/kernels/steppers/adaptive_explicit_step.clh) for retries and limits, and [precision rules](reference/single_precision_numerics_note.md) for time and reductions.
- [Simulation](../clode/simulation/) owns orchestration and results. The [time contract](reference/continuation_timebase_note.md) explains per-member starts, status, step counts and step sizes. Use [ownership and invalidation](reference/semantic_layout_audit.md) for state changes.
- [Observers](../clode/observers/) define options and output schemas. [Kernels](../clode/kernels/observers/) implement detection and measurement. See [channel routing](reference/observer_event_feature_variable_contract.md) and [output rules](reference/observer_readout_audit.md).
- [Runtime](../clode/runtime/) exposes device queries, selection and logging. Internal [OpenCL support](../clode/_opencl/) handles source assembly, build keys, buffers, transfers and execution. Check [runtime advisories](../docs/install.md#known-runtime-issues) before generalizing across drivers.

Use [top-level imports](../clode/__init__.py) for users. Preserve [compatibility paths](reference/compatibility_boundary_audit.md). See [test selection](../test/README.md) and the [release procedure](../CONTRIBUTING.md#preparing-a-release) for verification.
