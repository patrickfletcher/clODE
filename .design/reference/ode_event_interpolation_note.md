# ODE Event Interpolation and Refinement

Purpose: capture practical interpolation and event-refinement guidance for observer and trajectory workflows, with current emphasis on linear and three-point quadratic methods.
Read when: choosing event-time or event-state refinement methods, deciding minimum sample buffers for observer families, or updating shared interpolation helpers.
Update when: clODE adopts new interpolation helpers or event-detection semantics change materially.

## Current methods

- Threshold crossing times use inverse-linear interpolation. Keep three-point quadratic threshold refinement as a separate experiment. Check coarse and multi-crossing steps before changing the default.
- Extremum detection uses slopes. Follow the [bracket and fit rules](../../docs/numerical_accuracy.md#locating-peaks-and-troughs) for both primary and derived measurements. The endpoint Hermite fallback applies only to a confirmed reversal with insufficient or unsuitable quadratic data. A first-step reversal has two endpoints, and three collinear samples can still enclose a turn. Neither case supports a reliable three-sample vertex.
- Neighborhood anchors remain sampled. Exit time uses the boundary intersection with the straight state segment. Compare feature turns and exits by their fractions of the same step.

## Buffer geometry guidance

- `K=2` accepted-step buffers are sufficient for sampled detection and inverse-linear threshold time refinement.
- `K=3` accepted-step buffers are required for three-point quadratic refinement.
- Where a family already carries `K=3` state/slope history, quadratic refinement can often be adopted without introducing new rolling-buffer shape.

## Design constraints

- Keep detection semantics unchanged when adding refinement.
- Keep refinement local to event output computation; do not silently shift trigger semantics.
- Prefer bounded interpolation helpers with explicit edge-case handling.
- Require focused tests for coarse-step behavior, near-flat slopes, and multi-crossing intervals.

## Historical note

Earlier Hermite-forward exploration is archived for reference only:

- `.design/archived/interpolation_policy_refresh_2026_05_31/ode_event_interpolation_note.md`

## Evidence anchors

- `clode/kernels/clODE_utilities.cl`
- `clode/kernels/observers/observer_threshold_crossing.clh`
- `clode/kernels/observers/observer_normalized_schmitt_trigger.clh`
- `clode/kernels/observers/observer_local_maximum.clh`
- `clode/kernels/observers/observer_normalized_neighborhood_return.clh`
- `clode/kernels/observers/observer_feature_extrema.clh`
- `test/core_numerics/test_observer_localization.py`
- `test/core_numerics/test_observer_event_order.py`
- `test/kernel_components/test_kernel_math.py`
- `test/test_features.py`
