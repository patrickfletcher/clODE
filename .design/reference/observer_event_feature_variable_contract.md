# Trigger and measurement channels

Use the [configuration classes](../../clode/observers/types.py) to establish which variable defines an event and which supplies its measurements. Check the resolved indices in the [feature simulator](../../clode/simulation/features.py) and [kernels](../../clode/kernels/observers/). Use distinct signals in tests so a swapped index is observable.

| Config | Trigger | Measurement |
| --- | --- | --- |
| `ThresholdCrossingConfig` | `event_var` sets the directed crossing | `feature_var` supplies extrema and amplitude |
| `SchmittTriggerConfig` | `event_var` sets transitions, including any normalized slope gates | `feature_var` supplies extrema, amplitude and active dip |
| `NeighborhoodReturnConfig` | `event_var` determines the anchor. The exit uses the normalized state distance. | `feature_var` supplies extrema and amplitude |
| `LocalMaximumConfig` | The event and feature indices resolve to the same channel. | The kernel detects extrema on `fVarIx`. |

`min_amp` gates the range of the trigger channel. One-pass detection starts with the initial point. Normalized detection starts with the warmup range and may expand it. The threshold levels remain fixed. Retaining an auxiliary coordinate does not make it a selectable trigger.

**Schmitt slope gates.** The typed configuration accepts optional `dx_up_threshold` and `dx_down_threshold` for the [normalized detector](../../clode/kernels/observers/observer_normalized_schmitt_trigger.clh). Each uses a fraction of its warmup derivative extreme. `None` or zero disables that direction's gate. The [absolute detector](../../clode/kernels/observers/observer_schmitt_trigger.clh) uses only value thresholds. Check [boundary inequalities](../../docs/observers.md#how-detection-works) and the [sine and split-channel tests](../../test/test_features.py) before editing either detector.
