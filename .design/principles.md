# What clODE is for

**clODE combines high-performance ensemble simulation with on-device analysis of dynamical systems.** A researcher should be able to survey many initial conditions or parameter settings, measure the dynamics as each system evolves and trace a result back to the inputs and trajectory that explain it.

Design the API around what researchers know before a run and what they want to inspect afterward. They may know which traces to save up front or choose a model later from a map or feature table. For stochastic runs, they may need the particular realization that produced a measurement. The [roadmap](roadmap.md#current-focus) describes the cases guiding development.

A finite-time map can suggest where to look for a bifurcation. Establishing a solution branch or its stability requires separate evidence.

## How to judge a change

1. **Protect scientific meaning.** State the observable, observation interval, units, event rule and denominator. Distinguish an absence of events from a missing interval, truncated storage or failed integration. Keep member identity, attained time and stop reason available.
2. **Measure useful work.** Compare how many members reach the required result at a stated accuracy. Include failures, device memory, transfer and elapsed time. Investigate any change to a scientific classification, even if throughput improves.
3. **Keep analysis close to the solve.** A single accepted step can inform an event, a summary, a stop and a trace. Preserve those relationships and the internal state they require. Avoid forcing a full trajectory download to obtain a small result.
4. **Prefer established, testable numerics.** Separate the method, error estimate and controller. Favor economical storage and register use when measurements support it. Test both small problems with known answers and representative ensembles. Check precision where large times or small differences can alter conclusions.
5. **Make examples useful evidence.** Teach a reproducible research task. Share a model and independent check between tests and demonstrations where that improves both. Keep the small check easy to run and the expensive figure optional.
6. **Protect supported calls.** Compare results and costs through the existing public entry points before changing an interface. Make deprecations deliberate. A change to defaults, event meaning or output shapes deserves explicit review with affected users.

## Library boundaries

| In clODE | In examples or adapters | In independent applications |
| --- | --- | --- |
| Problem definition, ensemble inputs, integration, measurement, retention and diagnostics. Time protocols, reusable ensemble generation and stiff integration are development goals. | Plotting recipes, specialized sampling backends and model exchange. XPP and AUTO workflows matter where collaborators need to move from a sweep to detailed analysis. | Interactive exploration such as Gridtool, rendering and persistent model databases. These should be possible through the public API. |

Promote a repeated need into the library when it governs how a problem is solved or how results must be interpreted. Keep installation small. See [architecture](architecture.md) for current support and the [roadmap](roadmap.md) for proposals.
