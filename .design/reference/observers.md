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
| `LocalMaximumConfig` | The event and feature indices resolve to the same channel. | That same channel |

Every way of configuring an observer must resolve to the same indices. Test each route with two different signals.

Retaining an auxiliary coordinate does not make it a selectable trigger. Test with distinct signals so a swapped index is observable.

**Schmitt slope gates.** The [normalized detector](../../clode/kernels/observers/observer_normalized_schmitt_trigger.clh) uses `dx_up_threshold` and `dx_down_threshold` as fractions of the corresponding warmup derivative extremes. `None` or zero disables that direction's gate. The [absolute detector](../../clode/kernels/observers/observer_schmitt_trigger.clh) uses only value thresholds. Preserve the [boundary inequalities](../../docs/observers.md#how-detection-works) and check the [sine and split-channel tests](../../test/test_features.py).

## Initialization and history

[Host metadata](../../clode/_opencl/observer_metadata.py), the [source builder](../../clode/_opencl/source_builder.py) and compiled kernels must agree on precision, dimensions, macros and the output schema. The host treats persistent observer state as opaque. [Check field offsets](opencl.md#structs-and-execution-changes) before interpreting individual fields.

- `min_amp` gates the range of the trigger channel. One-pass detectors start with the initial point. Normalized detectors derive levels from [warmup](../../clode/kernels/initializeObserver.cl) using accepted endpoints, excluding the initial point. Measurement then begins from the original initial conditions. The range gate can expand while the levels stay fixed.
- Warmup and measurement can stop for different reasons, so the status of a measurement says nothing about its calibration. With a stochastic model, the replay must also restore the first slope and the auxiliary history that warmup overwrote.
- A range gate decides what is recorded. Update a detector's up and down state whether or not the gate is open.
- `max_event_count=0` removes the event goal. Otherwise the goal is compared with a count that carries over between calls.
- A `transient()` between two `features()` calls leaves a gap. `summary` averages the observed windows correctly across it. An event detector can't measure an interval that spans it.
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

For event detectors, `max_event_count` controls stopping. `max_event_timestamps` limits retained records, which can include times, states and auxiliary values. Events beyond storage capacity can still contribute to summaries. A primary count alone cannot identify every valid secondary record. Retention uses private memory per member, and a large retention can fail the launch without naming the setting. Reserve names in the output schema: `amplitude` or `IMI` with `local_max`, or `time` with retained threshold events, collide with variable names and raise `ValueError`. Preserve [dense table writes](opencl.md#output-validity-and-readback) and test zero auxiliaries separately from zero retained slots.

Crossing times use linear interpolation, so event times are less accurate than the state. [Test a mean](numerics.md#time-means-need-a-quadrature-rule) separately from the state too.

Check [configuration, warmup and deferred results](../../test/test_simulation_contracts.py) alongside [kernel helpers](../../test/kernel_components/test_kernel_math.py).
