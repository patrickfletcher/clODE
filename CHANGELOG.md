# Changelog

## 0.10.0

clODE requires Python 3.11 or newer and ships a pure-Python wheel with OpenCL kernels. PyOpenCL builds the kernels for a single selected CPU or GPU. Building the clODE package no longer requires a C++ compiler or Bazel. The MATLAB bindings are not included.

- Define a reusable model with `InitialValueProblem`, or pass variables, parameters and a right-hand side directly to a simulator.
- Select summary reductions or use event observers to retain transition times and corresponding state and auxiliary values.
- Inspect per-simulation completion status, step count and last accepted step size. Continued solves preserve each simulation's attained time and state.
- Fixed the [grid indexing of solver diagnostics](docs/continuation.md#match-diagnostics-to-a-parameter-grid). On multidimensional ensembles, status, final time, step count and both step sizes could appear at another member's coordinates. Remove any manual reordering used to compensate for this in development builds.
- [Manual continuation](docs/continuation.md#the-explicit-controls) now raises `ValueError` if `shift_x0()` or `shift_tspan()` would copy an unwritten or invalidated result. Resetting the time window preserves a promoted initial state even if Python has yet to fetch it.
- Fixed [adaptive time limits](docs/continuation.md#adaptive-step-limits) for BS23 and Dormand–Prince. Short windows and negative start times could cause overshoot or a failed step. Continued runs now retain the controller's next proposal instead of restarting at the minimum step after a completed window. This can change sample times and event measurements.
- BS23 and Dormand–Prince now reject trials with a nonfinite state, endpoint derivative or error estimate. They retry with a smaller step when possible and report `STEPPER_FAILED` if the minimum step fails.
- Fixed a write past the end of trajectory buffers. [Trajectory capacity](docs/trajectory_simulation.md#choosing-storage-and-checking-for-an-early-stop) includes the initial point. Members that fill storage early stop at the last saved sample and report `OUTPUT_CAPACITY_REACHED` unless the step limit also applies. Both `max_store` and `nout` must be positive.
- Fetching a trajectory now excludes unwritten slots from numeric conversion. Those slots could trigger a NumPy warning or `FloatingPointError` even when every saved value was finite.
- Calling `initialize_observer()` after `features(fetch_results=False)` now preserves the last output for `get_observer_results()`. Previously this sequence could raise a reshape error.
- See [known runtime issues](docs/install.md#known-runtime-issues) before running adaptive ensembles on PoCL 7.2 CPUs or large normalized Schmitt ensembles on Windows Intel CPUs.
- Compensated time and mean accumulation reduce loss of precision in long single-precision runs. Event-time interpolation and step-stage timing can change numerical results.
- **Schmitt `active dip` and `local_max` amplitude can now return `NaN`.** This happens when at least one interval is complete but none contains a detected trough. [Check for missing measurements](docs/observers.md#missing-measurements) before classifying or averaging results.

### Migrating from 0.8 or 0.9

Keep the exact clODE version and Python environment used for existing analyses. Test the [0.10 installation](docs/install.md) in a separate environment before changing any pins. The [0.9.0 release](https://pypi.org/project/clode/0.9.0/) and [final C++/Bazel source tree](https://github.com/patrickfletcher/clODE/tree/dac4d033ce2495d82de7a23e1c694cf0d7886641) remain available.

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

Absolute Schmitt transitions use value boundaries. Normalized Schmitt also supports optional slope gates. Check the gate settings when migrating from `threshold_2`. `max_event_timestamps` limits retained records. `max_event_count` can stop integration. `SolverParams`, `ObserverParams` and legacy `observer_*` keywords remain available. Use legacy settings separately from `observer_configuration`.

**Recheck event-based classifications before comparing releases.**

- Peak detection now handles first-step reversals and isolated zero slopes, and keeps fitted turns in the step where the slope reverses. Neighborhood anchors accept one intermediate equality on a downward crossing. Counts, times and the step at which an event cap stops a solve can change.
- Peaks are assigned to periods by their estimated position relative to the closing event. Schmitt uses full up-to-up periods, including the down phase. Dip uses the interpolated feature value at the closing up minus the last trough in that period. The 0.9 `threshold_2` calculation used the downstate mean as its reference. Amplitudes require a fresh trough.
- Retained event accessors preserve primary events at time zero and gaps before later secondary events.

Check `out.get_feature_names()` before exporting data. For Schmitt readouts, use `"up duration"`, `"down duration"` and `"active dip"` instead of `"upDuration"`, `"downDuration"` and `"activeDip"`. Compare the definition of `"n maxima"` with your use of `"peaks"` before substituting it. See the [observer guide](docs/observers.md) for each family's outputs.

**Repeated solves and validation**

With the default `update_x0=True`, `transient()`, `features()` and `trajectory()` advance both state and time. Do not also call `shift_tspan()` for the same advance. Use `set_tspan()` to reset the time window explicitly. Read `get_status()`, `get_step_count()` and `get_last_accepted_dt()` on the simulator rather than looking for solver diagnostics in observer outputs.

Compare a representative trajectory and event sequence against your pinned environment. Check time origins, event counts, retained timestamps, periods and any derived classifications before combining results across versions.
