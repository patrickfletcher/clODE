# Observers

Observers are the mechanism behind `FeatureSimulator`. They maintain per-ensemble state on the device and reduce trajectory information as integration proceeds, which lets clODE compute summary quantities without storing the full trajectory.

## Built-in observer modes

Choose an observer when constructing a `FeatureSimulator`.

```python
import clode


integrator = clode.FeatureSimulator(
    src_file="test/van_der_pol_oscillator.cl",
    variables={"x": 0.0, "y": 1.0},
    parameters={"mu": 1.0},
    observer=clode.Observer.schmitt_trigger,
    stepper=clode.Stepper.dormand_prince,
    t_span=(0.0, 1000.0),
)
```

## Choosing a detector

| Observer | What increments `event count` | Stored streams | Interval |
| --- | --- | --- | --- |
| `threshold_crossing`, `normalized_threshold_crossing` | A crossing in a selected direction | `event` | Crossing to crossing |
| `schmitt_trigger`, `normalized_schmitt_trigger` | An up transition | `up`, `down` | Up to next up |
| `local_max` | A local maximum | `localmax`, `localmin` | Peak to peak (`IMI`) |
| `normalized_neighborhood_return` | An exit from a ball around a sampled point in state space | `event` | Exit to exit |
| `summary` | No event detection | None | Trajectory summaries only |

With `direction=clode.EventDirection.either`, consecutive crossings can be half an oscillation apart. Use a single direction or Schmitt hysteresis for a full cycle. For a trajectory that crosses the same level several times per cycle, a neighborhood can distinguish passages using the other state variables.

## Observer parameters

Use `observer_configuration=` at construction or `set_observer_configuration(...)` on an existing simulator. Specify `observer=` when one configuration class can select either an absolute or a normalized detector.

Use `clode.ThresholdCrossingConfig` for both threshold-crossing families:

```python
integrator = clode.FeatureSimulator(
    ...,
    observer=clode.Observer.normalized_threshold_crossing,
    observer_configuration=clode.ThresholdCrossingConfig(
        event_var="x",
        feature_var="x",
        threshold=0.75,
        direction=clode.EventDirection.rising,
        min_amp=0.1,
        max_event_timestamps=16,
    ),
)
```

Use `clode.SchmittTriggerConfig` for the semantic Schmitt families:

```python
integrator.set_observer_configuration(
    clode.SchmittTriggerConfig(
        event_var="x",
        feature_var="x",
        max_event_count=128,
        max_event_timestamps=16,
        min_amp=0.1,
        x_up_threshold=0.3,
        x_down_threshold=0.2,
    ),
    observer=clode.Observer.normalized_schmitt_trigger,
)
```

Set `x_up_threshold >= x_down_threshold`. A positive gap reduces chatter. Equal levels still produce separate up and down streams.

Use `clode.LocalMaximumConfig` with `clode.Observer.local_max` for maxima-triggered extrema tracking:

```python
integrator.set_observer_configuration(
    clode.LocalMaximumConfig(
        event_var="x",
        min_amp=0.1,
        max_event_timestamps=16,
    ),
    observer=clode.Observer.local_max,
)
```

`LocalMaximumConfig` uses one variable for detection, stored extrema and the `min_amp` gate.

Use `clode.NeighborhoodReturnConfig` with `clode.Observer.normalized_neighborhood_return` when you want the lean normalized neighborhood-return trigger:

```python
integrator.set_observer_configuration(
    clode.NeighborhoodReturnConfig(
        event_var="x",
        feature_var="x",
        anchor_threshold=0.25,
        radius=0.15,
        min_amp=0.1,
        max_event_timestamps=16,
    ),
    observer=clode.Observer.normalized_neighborhood_return,
)
```

`anchor_threshold` selects a falling section on `event_var`. `radius` is measured in the full state space after each coordinate has been scaled by its warmup range.

Tune observer behavior with `set_observer_parameters(...)` when you want the older compatibility surface or need to pass the broad `ObserverParams` bundle.

```python
integrator.set_observer_parameters(
    event_var="x",
    feature_var="x",
    max_event_count=128,
    max_event_timestamps=16,
    min_amp=0.1,
    x_up_threshold=0.3,
    x_down_threshold=0.2,
)
```

`max_event_count` can stop integration at the end of the accepted step that confirms an event. The returned solver state can therefore be later than the interpolated event. `max_event_timestamps` only limits stored records. Changing it may rebuild the OpenCL program. Set it to zero to keep aggregates without storing events.

## How detection works

**Choose the trigger first.** `event_var` defines the crossing, peak or anchor and the units of `min_amp`. This gate compares the observed range (maximum minus minimum) against a floor. Reusing a voltage floor of 1 for a calcium trace with a range of 0.05 suppresses every calcium trigger. The floor does not filter individual voltage spikes.

- One-pass detectors use a running range from the initial sample onward. Absolute thresholds use model units.
- Normalized detectors use fractions of the warmup range. Warmup collects accepted step endpoints, excluding the initial point, then rewinds. The live pass keeps the levels fixed. Its range gate starts with the warmup range and can expand. Check short windows and monotone traces, where omitting the initial value can matter.

**Check the boundary rule.** Interpolation estimates where an accepted step met the rule. It cannot recover all the crossings hidden inside one step.

| Detector | Rule at the sampled endpoints | Time assigned |
| --- | --- | --- |
| Threshold | Rising when `previous <= level` and `current > level`. Falling reverses the inequalities. An initial equality or a touch followed by departure can qualify. | Linear crossing of the level |
| Schmitt, value only | The same rules alternate between the up and down levels. An initially high state must fall before its first up. | Linear crossing of the active level |
| Normalized Schmitt with a slope gate | An up requires both `x > up` and `dx > dx_up_threshold * dx_max`. A down requires `x <= down` and `dx >= dx_down_threshold * dx_min`, allowing a steep fall to flatten. | The later boundary if both become satisfied in one step, otherwise the boundary that becomes satisfied |
| Local maximum | The slope changes from positive to negative. A single intervening zero counts. Minima use the opposite signs. | The exact zero sample or a fitted turn within the sign-changing step |
| Neighborhood | Anchor at the first sample below the level after coming from above, allowing one equality in between. Then detect each inside-to-outside exit, including arrival on the radius. | Intersection of the straight step segment with the normalized ball |

Slope gates are optional per direction on `normalized_schmitt_trigger`. Give a fraction in `[0, 1]` of the respective warmup slope extreme. `None` or `0.0` disables a gate. The absolute Schmitt detector accepts only value boundaries.

A strict slope reversal can be found on the first step. A flat start, a same-sign touch such as `+, 0, +`, and several consecutive zero slopes do not establish a turn under this rule. A final zero without a following sample is unconfirmed. See [numerical accuracy](numerical_accuracy.md#locating-peaks-and-troughs) for the interpolation method and step-size checks.

## Which measurements belong to a period?

For threshold, Schmitt and neighborhood observers, `feature_var` supplies the peaks and troughs. It may differ from `event_var`. For example, use calcium to mark successive bursts and voltage to measure rapid oscillations.

```text
time                 0       1       3       5       7       9      10
calcium trigger      up                      down                   up
voltage                      peak    peak            peak    trough
                     |<--- up duration ----->|<--- down duration --->|
                     |<---------------- one period ----------------->|
```

This period has **three** voltage maxima, including the one at time 7 during the down phase. Its duty is 5/10. To count spikes only while calcium is high, inspect the trajectory and restrict the window explicitly.

- **Period and peak count** use completed intervals. A turn belongs to `(previous event, current event]`. If a peak and the closing event fall in one solver step, clODE compares their fractions within the step. An exact tie closes the current interval. A later peak starts the next one.
- **Schmitt active dip** is the interpolated feature value at the closing up minus the **last** detected trough within that interval. In the example it is `V(10) - V(9)`. An earlier, deeper trough would not replace the last one. This difference can be negative when the channels have different timing.
- **Amplitude** is a peak minus the last unused preceding trough. The split-channel observers accumulate pairs across the observation window, including partial periods. A pair can span a trigger. `local_max` uses a trough between consecutive counted peaks. A trough can supply one amplitude and one dip independently.

## Missing measurements

Two Schmitt up events establish a period. Measuring a dip also requires a detected trough in the feature variable.

- **Same variable.** A continuous voltage trace that crosses up, falls to the lower threshold and crosses up again must reach a minimum in between. A flat minimum is a known detection limitation. The [reversal rule](#how-detection-works) recognizes `−, +` and `−, 0, +`. With two or more consecutive zero slopes, as in `−, 0, 0, +`, clODE misses the trough even though it records the period.
- **Different variables.** Voltage can rise steadily between two calcium triggers. The calcium period and a voltage peak count of zero are well defined, but the voltage has no intervening trough.

| Situation | Returned summary |
| --- | --- |
| Fewer than two primary events | Zero for interval summaries, including Schmitt dip and `local_max` amplitude |
| One or more complete intervals, no eligible trough in any of them | `NaN` for minimum, maximum and mean of Schmitt dip or `local_max` amplitude. Periods still count. |
| Only some intervals have a trough | Dip or amplitude statistics use only valid measurements. A finite mean does not establish full coverage. |
| No trough-to-peak pairs in a split-channel observer | Amplitude summaries remain zero, even when periods exist. |

`ObserverOutput` returns a floating-point `NaN` for the affected measurement without raising an exception, even when the solve succeeds. Check [both the event count and the value](#reading-observer-output) before classifying, averaging or converting results to integers.

For example, suppose three simulations report up counts of `[2, 2, 0]` and minimum dips of `[24, NaN, 0]`. Only the first simulation has a measured dip. `np.nanmean` alone would include the zero placeholder and give `12`.

Check solver status separately. The API does not report how many intervals contributed to a summary. If missing measurements are unexpected, inspect representative traces. Smaller steps can resolve a missed reversal, but a genuinely flat minimum can still go undetected.

## Observer readout inventory

All event observers retain time, state and auxiliary coordinates for the requested number of records. They also summarize trajectory values (minimum, maximum and time mean) and state derivatives (minimum and maximum). `summary` supports selecting trajectory statistics without tracking events.

- Threshold and neighborhood observers report period, peak count and amplitude.
- Schmitt adds up duration, down duration, duty and active dip.
- `local_max` reports inter-maximum interval (`IMI`) and amplitude. Its event count is the number of counted peaks.

## Reading observer output

For a Schmitt observer with retained events, inspect counts and validity before using a dip in a classifier.

```python
import numpy as np

out = integrator.features()
status = integrator.get_status()
events = out.get_var_count("event")
periods = np.maximum(events - 1, 0)
dip = out.get_var_mean("active dip")
has_dip = (periods > 0) & np.isfinite(dip)
up_times = out.get_timestamps("up")
up_values = out.get_event_data("up", type="x")  # state or auxiliary name
```

Use `get_feature_names()` for exact names. `local_max` uses `"IMI"` for the interval and `type="value"` for the extremum channel. Neighborhood observers also report the anchor and range as `"{var}0"` and `"range {var}"`.

Retained records are zero-padded across an ensemble. Count primary slots per trajectory with `min(event count, max_event_timestamps)`. Time zero is valid. A down or minimum occupies the slot of its preceding up or peak. A gap leaves that slot zero so later records stay aligned. A trailing secondary record with all fields zero can be indistinguishable from padding. Inspect the trajectory if this ambiguity matters.

## Custom observers

Custom observer authoring is outside the public API.
