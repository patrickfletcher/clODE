<div id="observers"></div>

# Observer rules

Start with [feature extraction](feature_extraction.md) to choose and configure an observer. Use this page to interpret what was counted, when the event occurred and which measurements contributed to a summary.

<div id="built-in-observer-modes"></div>

## Choosing a detector

| Detector | What increments `event count` | Stored streams |
| --- | --- | --- |
| Threshold | A crossing in the selected direction | `event` |
| Schmitt | An up transition | `up`, `down` |
| Local maximum | A peak | `localmax`, `localmin` |
| [Neighborhood return](#how-neighborhood-returns-are-timed) | An exit from a ball around the sampled state | `event` |

The `period` field measures the interval between consecutive counted events. For local maxima the corresponding field is the inter-maximum interval (`IMI`). The summary observer records no events.

With `direction=clode.EventDirection.either`, consecutive crossings can be half an oscillation apart. Check that the selected event occurs once per cycle before interpreting the interval as a period.

## Observer parameters

Pass `observer_configuration=` when creating a simulator or call `set_observer_configuration(config, observer=...)` on an existing one. Specify the observer when a configuration can describe both an absolute and a normalized detector.

- **Threshold** uses `threshold` and `direction`. Select rising, falling or either.
- **Schmitt** uses `x_up_threshold >= x_down_threshold`. A positive gap reduces chatter. Equal levels still give separate up and down streams.
- **Local maximum** uses one `event_var` for detection, stored extrema and the range gate. Set it with `LocalMaximumConfig`. With the legacy keywords or `set_observer_parameters(event_var=...)`, detection can follow a different variable from the one reported.
- **Neighborhood return** uses a falling crossing of `anchor_threshold` on `event_var` to select the center of the ball. The threshold is a fraction of that variable's warmup range.

`max_event_count` can stop integration at the accepted endpoint that confirms an event. The solver time may therefore be later than the interpolated event. A step that also reaches the window end reports `COMPLETED`. Check the count alongside [status](continuation.md#solver-diagnostics-after-a-run). The default is 100, so a run with more events stops early with `TERMINAL_EVENT_REACHED`. Use `max_event_count=0` for no limit. The goal is tested for equality with the running count, so a member that reached it in an earlier call isn't stopped by it again. Set `0` when you continue a run in several calls.

`max_event_timestamps` limits retained records. Set it to zero to keep aggregates alone. Changing it may rebuild the OpenCL program. Existing code can still use `ObserverParams` and `set_observer_parameters(...)`.

## How detection works

**Choose the trigger first.** `event_var` defines the crossing, peak or anchor and the units of `min_amp`. This gate compares the observed range (maximum minus minimum) against a floor. Reusing a voltage floor of 1 for a calcium trace with a range of 0.05 suppresses every calcium trigger. The floor does not filter individual voltage spikes.

- One-pass detectors use a running range from the initial sample onward. Absolute thresholds use model units.
- Normalized detectors use a calibration pass (warmup) to estimate each member's range from accepted step endpoints, excluding the initial point. Measurement starts from the same initial state as calibration. The levels stay fixed, but the range used for `min_amp` can expand. Check short windows and monotone traces, where omitting the initial value can matter.

**Check the boundary rule.** Interpolation estimates where an accepted step met the rule. It cannot recover all the crossings hidden inside one step.

| Detector | Rule at the sampled endpoints | Time assigned |
| --- | --- | --- |
| Threshold | Rising when `previous <= level` and `current > level`. Falling reverses the inequalities. An initial equality or a touch followed by departure can qualify. | Linear crossing of the level |
| Schmitt, value only | The same rules alternate between the up and down levels. An initially high state must fall before its first up. | Linear crossing of the active level |
| Normalized Schmitt with a slope gate | An up requires both `x > up` and `dx > dx_up_threshold * dx_max`. A down requires `x <= down` and `dx >= dx_down_threshold * dx_min`, allowing a steep fall to flatten. | The later boundary if both become satisfied in one step, otherwise the boundary that becomes satisfied |
| Local maximum | The slope changes from positive to negative. A single intervening zero counts. Minima use the opposite signs. | The exact zero sample or a fitted turn within the sign-changing step |
| Neighborhood | Anchor at the first sample below the level after coming from above, allowing one equality in between. Then detect each inside-to-outside exit, including arrival on the radius. | Intersection of the straight step segment with the normalized ball |

Slope gates are optional per direction on `normalized_schmitt_trigger`. Give a fraction in `[0, 1]` of the respective warmup slope extreme. `None` or `0.0` disables a gate. The absolute Schmitt detector accepts only value boundaries.

The absolute Schmitt detector also applies `min_amp` to its transitions, not only to what it records. While the range seen so far is below `min_amp`, a down crossing is ignored, and the detector then stays up and can miss the next up crossing as well. Keep `min_amp` below the range reached by the first crossing, or count with a threshold observer.

A strict slope reversal can be found on the first step. A flat start, a same-sign touch such as `+, 0, +`, and several consecutive zero slopes do not establish a turn under this rule. A final zero without a following sample is unconfirmed. See [numerical accuracy](numerical_accuracy.md#locating-peaks-and-troughs) for the interpolation method and step-size checks.

### How neighborhood returns are timed

During a burst, voltage can cross the same level many times. The orbit might pass near a particular combination of voltage and calcium only once per burst. Use `normalized_neighborhood_return` to time repeated visits to that region of state space.

A Poincaré return map pairs successive points where the orbit crosses a section in a chosen direction. Here a falling crossing serves only to choose the center of a ball. The detector centers it on the first sampled state below the level, scales each coordinate by its warmup range and ignores coordinates with zero range.

The **first exit** marks departure. To count another exit, the solver must first sample the orbit back inside the ball. The `period` field measures time from one exit to the next, including the time spent inside on the next visit. A single exit gives no evidence of a return.

A fast visit can fall entirely between accepted steps. Check that the orbit visits the ball once per cycle and that the [exit times](numerical_accuracy.md#neighborhood-return-exit-times) hold up when you reduce the step size.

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

Two Schmitt up events complete an interval. Measuring a dip also requires a detected trough in the feature variable.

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

The time mean weights each accepted step by the value at its end, a first-order rule. A mean from a coarse step or a loose adaptive tolerance can be far from the integral of the trajectory even when the final state is accurate. Reduce `dtmax` or the fixed step until the mean stops changing, and compare with an integral you know. Minima and maxima come from accepted endpoints and omit the initial point, so include the initial state yourself and refine the step to check a peak.

- Threshold and neighborhood observers report period, peak count and amplitude.
- Schmitt adds up duration, down duration, duty and active dip.
- `local_max` reports inter-maximum interval (`IMI`) and amplitude. Its event count is the number of counted peaks.

## Reading observer output

Use the [Schmitt example](feature_extraction.md#other-detectors) with retained events. Check the count and the value before comparing dips across complete windows.

```python
import numpy as np

out = integrator.features()
status = integrator.get_status()
events = out.get_var_count("event")
periods = np.maximum(events - 1, 0)
dip = out.get_var_mean("active dip")
has_dip = (periods > 0) & np.isfinite(dip)
use = (status == clode.SolverStatus.COMPLETED) & has_dip
up_times = out.get_timestamps("up")
up_values = out.get_event_data("up", type="x")  # state or auxiliary name
```

Use `get_feature_names()` for exact names. `local_max` uses `"IMI"` for the interval and `type="value"` for the extremum channel. Neighborhood observers also report the anchor and range as `"{var}0"` and `"range {var}"`.

Retained records are zero-padded across an ensemble. Count primary slots per trajectory with `min(event count, max_event_timestamps)`. Time zero is valid. A down or minimum occupies the slot of its preceding up or peak. A gap leaves that slot zero so later records stay aligned. A trailing secondary record with all fields zero can be indistinguishable from padding. Inspect the trajectory if this ambiguity matters.

### Find events for a grid cell

For a [parameter grid](continuation.md#match-diagnostics-to-a-parameter-grid) of shape `(ny, nx)`, read the count at `events[iy, ix]`. Both `get_timestamps()` and `get_event_data()` insert the event axis **between the two grid axes**. On a 2 × 3 grid with three retained slots, `up_times` has shape `(2, 3, 3)`. Use `up_times[iy, :, ix]` for that cell and keep only its valid slots. Taking `up_times[iy, ix, :]` would mix different members.

Both methods remove axes of length one. With just one retained slot on the same grid, use `up_times[iy, ix]`. If storage is enabled and no member records an up event, `up_times` is empty.

## Custom observers

Custom observer authoring is outside the public API.
