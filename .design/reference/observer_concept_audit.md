# From an observer definition to a result

Use this path when changing a measurement. Watch for changes to initialization, detection, accumulation or storage that could affect the same reported value.

1. **Resolve the request.** [Configuration types](../../clode/observers/types.py) and [definitions](../../clode/observers/_definitions.py) determine the family, channels, runtime settings, retained event slots and feature schema. Preserve [channel routing](observer_event_feature_variable_contract.md) on both typed and compatibility paths.
2. **Build and allocate.** [Metadata](../../clode/_opencl/observer_metadata.py) and the [source builder](../../clode/_opencl/source_builder.py) must agree with the selected kernel about precision, shape, macros and field order. Check [device layouts](pyopencl_leverage_audit.md) before reading opaque state or reusing an allocation.
3. **Initialize.** A normalized detector uses a [warmup pass](../../clode/kernels/initializeObserver.cl) to derive levels. It samples accepted endpoints, then measures from the original initial conditions. [Explicit initialization](../../clode/simulation/features.py) preserves the previous feature table, including a deferred result.
4. **Measure.** [Feature integration](../../clode/kernels/features.cl) advances observer history only after an accepted step. The observer receives elapsed time from the solver and preserves its accumulated state across ordinary continued calls.
5. **Return data.** Each family writes its [declared columns](observer_readout_audit.md). Check the denominator behind a measurement as well as its value. Missing troughs, incomplete periods and zero events have different consequences.

## Accepted-step history

The six event detectors use the [three-sample helpers](../../clode/kernels/observers.cl) to keep elapsed coordinates aligned with state, slope and auxiliary samples. Two endpoints suffice for a linear crossing. Extrema and competing events on one step still need the [refinement and ordering rules](ode_event_interpolation_note.md). Retain that history across calls even when no event coordinates are saved.

Keep rolling updates shared and scientific rules in the [family kernels](../../clode/kernels/observers/). Give pointer helpers explicit address spaces and lengths. Check initial history, same-step event order, zero auxiliaries and zero retention separately.

## Evidence

Use [config and warmup tests](../../test/test_simulation_contracts.py), [feature tests](../../test/test_features.py), [event ordering](../../test/core_numerics/test_observer_event_order.py), [minima](../../test/core_numerics/test_observer_minima.py) and [kernel helper checks](../../test/kernel_components/test_kernel_math.py) as appropriate.
