# Observers and measurements

Use the [user guide](../../docs/feature_extraction.md) to configure a measurement and the [observer rules](../../docs/observers.md) to interpret it. When changing an observer, trace one result from the request to the returned column. A change at any stage can alter the scientific meaning.

## Resolve the request

[Configuration types](../../clode/observers/types.py) and [definitions](../../clode/observers/_definitions.py) determine the family, channels, settings, retained slots and feature schema. Check the resolved indices in the [feature simulator](../../clode/simulation/features.py) and [family kernels](../../clode/kernels/observers/). Both typed and [compatibility inputs](../architecture.md#compatibility) must route the same signals.

### Trigger and measurement channels

| Config | Trigger | Measurement |
| --- | --- | --- |
| `ThresholdCrossingConfig` | `event_var` sets the directed crossing | `feature_var` supplies extrema and amplitude |
| `SchmittTriggerConfig` | `event_var` sets transitions, including any normalized slope gates | `feature_var` supplies extrema, amplitude and active dip |
| `NeighborhoodReturnConfig` | `event_var` determines the anchor. The exit uses the normalized state distance. | `feature_var` supplies extrema and amplitude |
| `LocalMaximumConfig` | The event and feature indices resolve to the same channel. | The kernel detects extrema on `fVarIx`. |

Only the typed configuration guarantees that the two indices match. With the legacy keywords or `set_observer`, `local_max` detects on the feature channel but gates, stores and labels with the event channel, which [counts the wrong signal](../known-issues.md#local_max-follows-the-wrong-variable-with-legacy-settings). Fix it in the kernel by using the event index throughout, and test every route with two different signals.

Retaining an auxiliary coordinate does not make it a selectable trigger. Test with distinct signals so a swapped index is observable.

**Schmitt slope gates.** The [normalized detector](../../clode/kernels/observers/observer_normalized_schmitt_trigger.clh) uses `dx_up_threshold` and `dx_down_threshold` as fractions of the corresponding warmup derivative extremes. `None` or zero disables that direction's gate. The [absolute detector](../../clode/kernels/observers/observer_schmitt_trigger.clh) uses only value thresholds. Preserve the [boundary inequalities](../../docs/observers.md#how-detection-works) and check the [sine and split-channel tests](../../test/test_features.py).

## Initialization and history

[Host metadata](../../clode/_opencl/observer_metadata.py), the [source builder](../../clode/_opencl/source_builder.py) and compiled kernels must agree on precision, dimensions, macros and the output schema. The host treats persistent observer state as opaque. [Check field offsets](opencl.md#structs-and-execution-changes) before interpreting individual fields.

- `min_amp` gates the range of the trigger channel. One-pass detectors start with the initial point. Normalized detectors derive levels from [warmup](../../clode/kernels/initializeObserver.cl) using accepted endpoints, excluding the initial point. Measurement then begins from the original initial conditions. The range gate can expand while the levels stay fixed.
- Warmup exports no status. If it stops early, runs out of steps or follows a transient that would have failed, the levels are still computed and measurement reports only its own status, so [calibration can look successful](../known-issues.md#normalized-calibration-status-is-invisible). Any fix should record a per-member calibration status and time. With a stochastic model, the replay must also restore the first slope and the auxiliary history that warmup overwrote.
- The absolute Schmitt gate blocks transitions as well as records, so the detector can stay in the wrong state. Update the up and down state always and apply the gate to recording only.
- Event kernels stop when `eventcount == maxEventCount`, so a member past its goal on a continued call is never stopped again. [Whether the goal is a total or applies per call](../known-issues.md#an-event-goal-works-once) is an [open decision](../api.md#open). `max_event_count=0` removes the limit.
- `FeatureSimulator` keeps an observer initialized through `transient()`, so a later `features()` [continues old samples](../known-issues.md#transient-between-features-calls-leaves-stale-event-history) across the skipped time. Until the [decision](../api.md#open) is made, pass `initialize_observer=True` after a transient.
- [Feature integration](../../clode/kernels/features.cl) advances history only on accepted steps. The solver supplies [elapsed time and accepted width](numerics.md#time-and-accumulation). Ordinary continued calls preserve the observation. Explicit initialization resets observer state while leaving the previous feature table available, even for a deferred read.
- The six event detectors use [three-sample helpers](../../clode/kernels/observers.cl) to keep elapsed coordinates aligned with state, slope and auxiliary samples. Preserve history across calls even when no event coordinates are saved. Keep rolling updates shared and scientific rules in the family kernels. Give pointer helpers explicit address spaces and lengths.

## Event placement and order

First decide whether an event occurred. Refining its location must preserve the trigger rule. Bound the estimate to the accepted step. Compare competing events by their fractions of that step.

| Event | What the refinement needs |
| --- | --- |
| [Threshold crossing](../../clode/kernels/observers/observer_threshold_crossing.clh) | Two endpoints suffice for inverse-linear interpolation. Refinement cannot recover every crossing hidden within a coarse step. |
| [Local extrema](../../clode/kernels/observers/observer_local_maximum.clh) and [feature turns](../../clode/kernels/observers/observer_feature_extrema.clh) | Confirm a reversal from slopes. A quadratic vertex needs three suitable samples. An early reversal can have only two endpoints, and even three collinear values can enclose a turn. Use the endpoint Hermite fallback only for a confirmed reversal when the quadratic fit is unavailable or unsuitable. Follow the [bracket and fit rules](../../docs/numerical_accuracy.md#locating-peaks-and-troughs). |
| [Neighborhood exit](../../clode/kernels/observers/observer_normalized_neighborhood_return.clh) | The anchor remains sampled. The boundary intersection with the straight state segment gives the exit time. Order feature turns relative to that exit. |

Check [shared interpolation helpers](../../clode/kernels/clODE_utilities.cl) with [localization tests](../../test/core_numerics/test_observer_localization.py), [same-step ordering](../../test/core_numerics/test_observer_event_order.py) and [minima](../../test/core_numerics/test_observer_minima.py). Include initial history, near-flat slopes and coarse steps.

## Returned fields

[ObserverOutput](../../clode/simulation/results.py) reads the table declared by the Python definitions. Preserve the field order, the denominator behind each measurement and the [missing measurement rules](../../docs/observers.md#missing-measurements).

| Family | Keep these distinctions |
| --- | --- |
| Summary | `SummaryObserverSelection` specializes reductions and persistent storage for states, auxiliaries and slopes. |
| Threshold and neighborhood | One primary event stream. `period` measures successive events. Neighborhood anchors and ranges belong to that detector. |
| Schmitt | The up and down streams have separate records. Up events define periods. Preserve up and down duration, duty and active dip. |
| Local maximum | Separate maximum and minimum streams. Keep the `value` alias for the extremum channel and the inter-maximum interval (IMI) names. There is no separate `n maxima` summary. |

For event detectors, `max_event_count` controls stopping. `max_event_timestamps` limits retained records, which can include times, states and auxiliary values. Events beyond storage capacity can still contribute to summaries. A primary count alone cannot identify every valid secondary record. Retention uses private memory per member, and a large retention can [fail the launch](../known-issues.md#retained-events-use-private-memory) without naming the setting. Reserve names in the output schema: `amplitude` or `IMI` with `local_max`, or `time` with retained threshold events, collide with variable names and raise `ValueError`. Preserve [dense table writes](opencl.md#output-validity-and-readback) and test zero auxiliaries separately from zero retained slots.

Every observer integrates its time means with the end-of-step value, so a [first-order error](numerics.md#time-means-need-a-quadrature-rule) enters each `mean` column. Event times are also [less accurate than the state](../known-issues.md#event-times-are-less-accurate-than-the-state). Crossing times use linear interpolation. An unused helper, `cubicHermiteInterpTimeOfValue`, could give a cubic estimate. Its order is expected to be higher but unverified, so compare it with the linear rule at a level where the curvature is nonzero.

Check [configuration, warmup and deferred results](../../test/test_simulation_contracts.py) alongside [kernel helpers](../../test/kernel_components/test_kernel_math.py). [Selective threshold outputs](../plans/unified-solver.md#selective-threshold-outputs) are a proposed experiment.
