# Changelog

## 0.10.0 (unreleased)

clODE now ships a pure-Python wheel with OpenCL kernels. PyOpenCL builds the kernels for a single selected CPU or GPU. Building the clODE package no longer requires a C++ compiler or Bazel. The MATLAB bindings are not included.

- Define a reusable model with `InitialValueProblem`, or pass variables, parameters and a right-hand side directly to a simulator.
- Select summary reductions or use event observers to retain transition times and corresponding state and auxiliary values.
- Inspect per-simulation completion status, step count and last accepted step size. Continued solves preserve each simulation's attained time and state.
- Compensated time and mean accumulation reduce loss of precision in long single-precision runs. Event-time interpolation and step-stage timing can change numerical results.

### Migrating from 0.8 or 0.9

Keep the exact clODE version and Python environment used for existing analyses. Test the [source installation](docs/install.md) in a separate environment before changing any pins. The [0.9.0 release](https://pypi.org/project/clode/0.9.0/) and [final C++/Bazel source tree](https://github.com/patrickfletcher/clODE/tree/dac4d033ce2495d82de7a23e1c694cf0d7886641) remain available.

**Imports and setup**

- `from clode import Simulator, FeatureSimulator, TrajectorySimulator` still works. For new code, import result types such as `TrajectoryOutput` from `clode.simulation`. Flat modules such as `clode.trajectory` remain compatibility imports.
- For older `CLODEFeatures` or `CLODETrajectory` calls, use `FeatureSimulator` or `TrajectorySimulator`. Supply `variables` and `parameters` as name-to-value mappings, `t_span` as a pair, and use `set_ensemble()` for batches. A fetched trajectory has `.t` and `.x`; a multi-member ensemble returns a list of trajectories.
- Select one `device_id` rather than `device_ids`. Use `clode.configure_logging(level="INFO")` and `clode.get_logger()` instead of `LogLevel` and `set_log_level()`.

**Observers and readouts**

Observer names are not aliases. Choose the detector by the event you need:

| Earlier choice | Starting point in 0.10 |
| --- | --- |
| `Observer.basic` or `basic_all_variables` | `Observer.summary` with optional `SummaryObserverSelection` |
| `Observer.threshold_2` with separate up/down transitions | `Observer.normalized_schmitt_trigger` for fractions of the warmup range, or `Observer.schmitt_trigger` for absolute thresholds |
| `Observer.neighbourhood_2` | `Observer.normalized_neighborhood_return` with `NeighborhoodReturnConfig`; check the anchor threshold and radius |

For example, to measure periods instead of the default summary in the [README oscillator](README.md#quick-start), use the same `van_der_pol` function with:

```python
simulator = clode.FeatureSimulator(
    rhs_equation=van_der_pol,
    variables={"x": 1.0, "y": 1.0},
    parameters={"mu": 0.5},
    t_span=(0.0, 200.0),
    observer=clode.Observer.normalized_schmitt_trigger,
    observer_configuration=clode.SchmittTriggerConfig(
        event_var="x",
        feature_var="x",
        x_up_threshold=0.7,
        x_down_threshold=0.3,
        max_event_timestamps=5,
    ),
)
out = simulator.features()
print(out.get_var_mean("period"))
print(out.get_timestamps("up"))
```

Schmitt transitions use value boundaries, not the derivative gates of `threshold_2`. `max_event_timestamps` limits retained samples; `max_event_count` can stop integration. `SolverParams`, `ObserverParams` and legacy `observer_*` keywords remain available, but don't mix legacy observer settings with `observer_configuration`.

Check `out.get_feature_names()` before exporting data. For Schmitt readouts, use `"up duration"`, `"down duration"` and `"active dip"` instead of `"upDuration"`, `"downDuration"` and `"activeDip"`. Compare the definition of `"n maxima"` with your use of `"peaks"` before substituting it. See the [observer guide](docs/observers.md) for each family's outputs.

**Repeated solves and validation**

With the default `update_x0=True`, `transient()`, `features()` and `trajectory()` advance both state and time. Do not also call `shift_tspan()` for the same advance. Use `set_tspan()` to reset the time window explicitly. Read `get_status()`, `get_step_count()` and `get_last_accepted_dt()` on the simulator rather than looking for solver diagnostics in observer outputs.

Compare a representative trajectory and event sequence against your pinned environment. Check time origins, event counts, retained timestamps, periods and any derived classifications before combining results across versions.
