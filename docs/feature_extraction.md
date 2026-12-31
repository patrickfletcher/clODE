<div id="feature-extraction"></div>

# Measure features during a solve

Use `FeatureSimulator` when you need a few measurements from each member. An **observer** updates them on the device as the solver advances. You can keep a count or time mean without saving a trajectory. Retaining event coordinates uses additional memory.

## Which observer should I use?

| Measurement | Choose from `clode.Observer` |
| --- | --- |
| [Summary statistics](#summary-selection) | `summary` (default) |
| [Crossings of one level](#threshold-crossings) | `threshold_crossing` or `normalized_threshold_crossing` |
| [Up and down transitions](#other-detectors) | `schmitt_trigger` or `normalized_schmitt_trigger` |
| Peak times and intervals | `local_max` |
| [Repeated visits to a neighborhood](observers.md#how-neighborhood-returns-are-timed) | `normalized_neighborhood_return` |

Choose absolute levels when the value has physical meaning. Normalized detectors derive levels from a calibration pass (warmup) for each member. See [the detection rules](observers.md#how-detection-works) for equality, slope gates and how the warmup range is measured.

## Configuring your chosen observer

<div id="threshold-crossing-observers"></div>

### Threshold crossings

To estimate the interval between rising crossings of `x = 0`, reuse the definition of `van_der_pol`, imports and `mu_values` from [Getting Started](getting_started.md). A fresh simulator starts at the original initial conditions.

```python
problem = dict(
    rhs_equation=van_der_pol,
    variables={"x": 1.0, "y": 1.0},
    parameters={"mu": 0.1},
    t_span=(0.0, 200.0),
)
simulator = clode.FeatureSimulator(
    **problem,
    observer=clode.Observer.threshold_crossing,
    observer_configuration=clode.ThresholdCrossingConfig(
        event_var="x",
        feature_var="x",
        threshold=0.0,
        direction=clode.EventDirection.rising,
        max_event_timestamps=16,
    ),
)
simulator.set_ensemble(parameters={"mu": mu_values})
```

`event_var` selects the trigger. For threshold, Schmitt and neighborhood observers, `feature_var` selects the state variable used to measure peaks and amplitudes. You can trigger on a slow variable and count peaks in a faster one.

### Reading observer results

```python
output = simulator.features()
counts = output.get_var_count("event")
periods = output.get_var_mean("period")
complete = simulator.get_status() == clode.SolverStatus.COMPLETED
use = complete & (counts >= 2) & np.isfinite(periods)
print(mu_values[use], periods[use])
times = output.get_event_data("event", type="time")
states = output.get_event_data("event", type="x")
```

This comparison asks for a complete time window and at least one complete interval. It includes the initial transient. A crossing interval represents an oscillation period only if there is one such crossing per cycle. Check representative traces and [refine the step](numerical_accuracy.md).

The example retains up to 16 crossings per member. Later crossings still contribute to the statistics. Inspect `output.get_feature_names()` for available fields. See how to [read retained records](observers.md#reading-observer-output) and [find events for a grid cell](observers.md#find-events-for-a-grid-cell).

<div id="schmitt-trigger-observers"></div>

### Other detectors

Reuse `problem` to detect alternating up and down transitions. See [observer parameters](observers.md#observer-parameters) for units and ranges.

```python
observer = clode.Observer.normalized_schmitt_trigger
config = clode.SchmittTriggerConfig(
    event_var="x", feature_var="x", x_up_threshold=0.7,
    x_down_threshold=0.3, max_event_timestamps=16,
)
integrator = clode.FeatureSimulator(
    **problem, observer=observer, observer_configuration=config
)
integrator.set_ensemble(parameters={"mu": mu_values})
```

<div id="local-maximum-observer"></div>
<div id="neighborhood-return-observer"></div>

For peaks or neighborhood exits, substitute one of the following pairs before constructing the simulator.

```python
observer = clode.Observer.local_max
config = clode.LocalMaximumConfig(event_var="x", max_event_timestamps=16)
```

```python
observer = clode.Observer.normalized_neighborhood_return
config = clode.NeighborhoodReturnConfig(
    event_var="x", feature_var="x", anchor_threshold=0.25,
    radius=0.15, max_event_timestamps=16,
)
```

<div id="summary-observer-optional-config"></div>

### Summary selection

When you need only selected reductions, specify them at construction. The default summary includes the maximum, minimum and time mean of every state and auxiliary variable, and the maximum and minimum slope of every state.

```python
selection = clode.SummaryObserverSelection(
    state={"x": ("max", "mean"), "y": ("min",)},
    slope={"x": "min"},
)
summary = clode.FeatureSimulator(**problem, summary_selection=selection)
summary.set_ensemble(parameters={"mu": mu_values})
values = summary.features()
print(values.get_var_mean("x"), values.get_var_min_slope("x"))
```

## If a nearly constant trace produces events

A tiny fluctuation can span a normalized threshold. Set `min_amp` in the units of `event_var`. Compare a quiet trace and the smallest oscillation you want to keep. Choose a floor between their ranges and check both counts. See the [worked example](numerical_accuracy.md#amplitude-floor-with-min_amp).

<div id="continuation-and-repeated-calls"></div>

## What carries over between calls?

A second `features()` call normally continues the state, time and observer measurements. To discard a transient, use `transient()` **before** the first measurement. A `transient()` between two `features()` calls does not reset the observer, so the next call continues the old samples across the skipped time and event times can come out too early. Pass `features(initialize_observer=True)` after it, or whenever you want a fresh observation from the current state. Check [early stops and repeated windows](continuation.md#feature-windows-and-observer-state) before combining results.

If you defer a read with `features(fetch_results=False)`, `get_observer_results()` remains available after `initialize_observer()`. Fetch the previous result before the next `features()` replaces it.
