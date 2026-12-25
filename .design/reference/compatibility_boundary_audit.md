# Compatibility boundaries

Use the [public API reference](../../docs/api_reference.md) for new examples and the [package map](../package_state.md) to locate implementations. Check existing users before changing accepted input, defaults, output names or shapes.

- Use top-level `clode` imports. Keep existing flat re-exports such as `clode.solver` and `clode.features` working during internal moves. A deprecation needs a supported replacement, migration guidance and tests.
- Prefer the named `Observer` families, [typed configurations](observer_event_feature_variable_contract.md) and `SummaryObserverSelection`. Preserve `get_observer_configuration()` and `set_observer_configuration(...)` round trips. The selected family determines whether levels are absolute or normalized.
- `ObserverParams`, `observer_*` keywords and `set_observer_parameters(...)` remain adapters. Check that equivalent inputs produce the same resolved request. Legacy fields such as `eps_dx` and `min_imi` do not define new detector behavior.
- `SolverParams` combines integration and trajectory settings for callers. Internally keep integration policy, trajectory retention, observer settings and event retention distinct.
- Kernel identifiers, header names, runtime structs and raw buffers are implementation details. Preserve the [readout contract](observer_readout_audit.md) when reorganizing them.

[Public contract tests](../../test/test_simulation_contracts.py) cover parameter changes, configuration round trips and invalidation.
