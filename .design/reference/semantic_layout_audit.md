# Where state and configuration belong

Start at the [package map](../package_state.md). Use these boundaries when changing an interface, cache or device representation.

| Question | Responsibility | Check before moving it |
| --- | --- | --- |
| Which problems are being solved? | [InitialValueProblem](../../clode/problem/ivp.py) owns the equations, named inputs, member rows and remembered shape. Simulator setters delegate to it. | Broadcasting, repeated settings and explicit rows preserve the same member mapping through every result. |
| What did the caller request? | [Simulation settings](../../clode/simulation/params.py) separate integration controls from trajectory retention. [Observer definitions](../../clode/observers/_definitions.py) resolve measurement semantics. | Changes to storage alone should preserve the intended numerical method. A capacity stop still affects the attained state. |
| What must survive between calls? | Solver state includes per-member clocks, step proposals and execution status. Persistent observer and random state have separate lifetimes. | Follow the [time contract](continuation_timebase_note.md) and check both fetched and deferred results before and after input changes. |
| What did the caller receive? | [Results](../../clode/simulation/results.py) expose retained values. The simulator caches downloads. | A cached result must correspond to the solve and schema that produced it. Check [readback validity](pyopencl_leverage_audit.md#output-validity-and-readback). |
| What must be compiled? | Python [stepper definitions](../../clode/simulation/_stepper_definitions.py) and observer definitions feed [build specifications](../../clode/_opencl/models.py). [Source assembly](../../clode/_opencl/source_builder.py), caching, allocation and dispatch belong in `_opencl`. | Distinguish inputs that change source or layout from runtime values. Test rebuild, reallocation and result invalidation separately. |

Keep the three public simulators as workflow entry points. An internal shared loop can still use specialized builds, separate warmup launches and different retention policies. Derive any new abstraction from a concrete second use. A change to file placement alone cannot settle the lifetime of a buffer or a scientific definition.

## Invalidation and readback

[SolverState](../../clode/simulation/_state.py) tracks the nominal window, current time, step size, diagnostics and pending synchronization of the initial state. [Executors](../../clode/_opencl/executors.py) own transfers. Host mirrors may lag device state.

- Problem data and solver settings reset device step size. A time-window reset alone preserves the current proposal. Preserve any pending download of a promoted initial state.
- Invalidate cached results on input changes. Check whether a valid solve exists before serving a deferred result. Preparing an observer for the next solve still permits reading the previous feature table.
- Solver progress, observer event counts and retained sample counts answer different questions. Keep them distinct even if a result object groups several diagnostics.

Check [executor lifetime tests](../../test/test_opencl_executors.py) and [public contracts](../../test/test_simulation_contracts.py) together.
