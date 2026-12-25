# What an observer returns

The [observer catalog](../../docs/observers.md) defines detection, complete intervals and missing values. Use this note when changing output names, selection or storage.

## Current contract

[Python definitions](../../clode/observers/_definitions.py) determine the feature columns a compiled observer must write. [ObserverOutput](../../clode/simulation/results.py) reads the resulting table. Keep its lifetime separate from the persistent history needed for the next step.

| Family | Keep these distinctions |
| --- | --- |
| Summary | `SummaryObserverSelection` specializes reductions and persistent storage for states, auxiliaries and slopes. |
| Threshold and neighborhood | One primary event stream. `period` measures successive events. Neighborhood anchors and ranges belong to that detector. |
| Schmitt | The up and down streams have separate records. Up events define periods. Preserve up and down duration, duty and active dip. |
| Local maximum | Separate maximum and minimum streams. Keep the `value` alias for the extremum channel and the inter-maximum interval (IMI) names. There is no separate `n maxima` summary. |

For event detectors, `max_event_count` controls stopping. `max_event_timestamps` bounds retained records. A summary may use events beyond storage capacity. Retained events can include timestamps, state and auxiliary coordinates. A primary count alone cannot identify every valid secondary record. Preserve [missing measurement rules](../../docs/observers.md#missing-measurements) and [dense table writes](pyopencl_leverage_audit.md#output-validity-and-readback).

## Selective threshold outputs

**Candidate experiment.** Use the two threshold observers to compare build-time selection against their existing full output. Keep family-specific configuration and full-output defaults. Separate three possible groups.

| Group | Contents |
| --- | --- |
| Event geometry | Count, times and retained coordinates |
| Oscillation core | Period, amplitude and maxima summaries |
| Trajectory summary | State and auxiliary reductions and slope extrema |

Check names, order, shapes, event meaning, stop times and continued results against the full version. Vary retained slots and test no events, one event and excess events. Keep internal counters and history needed for correct detection even when a column is omitted.

Show that selection changes the schema, build key and persistent layout. Measure bytes, writes, register pressure where available and run time. Slicing a host table proves no device savings. Only extend selection to other families if the benefit justifies more builds and their test combinations. Compare with the [broader design](../development_roadmap.md#design-the-solve-around-the-result).
