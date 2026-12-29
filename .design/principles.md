# What clODE is for

**clODE combines high-performance ensemble simulation with on-device analysis of dynamical systems.** A researcher should be able to survey many initial conditions or parameter settings, measure the dynamics as each system evolves and trace a result back to the inputs and trajectory that explain it.

It is developed first for the research of its developers and their collaborators. Wider use is welcome.

Design the API around what researchers know before a run and what they want to inspect afterward. They may know which traces to save up front or choose a model later from a map or feature table. For stochastic runs, they may need the particular realization that produced a measurement. [Try every design](api.md#try-every-design-on-real-uses) on the uses we know about.

A finite-time map can suggest where to look for a bifurcation. Establishing a solution branch or its stability requires separate evidence.

## How to judge a change

1. **Protect scientific meaning.** State the observable, observation interval, units, event rule and denominator. Distinguish an absence of events from a missing interval, truncated storage or failed integration. Keep member identity, attained time and stop reason available.
2. **Measure useful work.** Compare how many members reach the required result at a stated accuracy. Include failures, device memory, transfer and elapsed time. Investigate any change to a scientific classification, even if throughput improves.
3. **Keep analysis close to the solve.** A single accepted step can inform an event, a summary, a stop and a trace. Preserve those relationships and the internal state they require. Avoid forcing a full trajectory download to obtain a small result.
4. **Prefer established, testable numerics.** Separate the method, error estimate and controller. Favor economical storage and register use when measurements support it. Test both small problems with known answers and representative ensembles. Check precision where large times or small differences can alter conclusions.
5. **Make examples useful evidence.** Teach a reproducible research task. Share a model and independent check between tests and demonstrations where that improves both. Keep the small check easy to run and the expensive figure optional.
6. **Change calls deliberately.** Prefer one planned and documented change, tested with dependent projects, over long-lived adapters. Compare results and costs through the existing public entry points before changing an interface. A change to defaults, event meaning or output shapes deserves explicit review with affected users.
7. **Keep execution out of the science.** Splitting an ensemble, pausing a run or copying in the background must not change members, events or samples. See [where each setting belongs](api.md#give-every-setting-one-home).

## Library boundaries

| In clODE | In examples or adapters | In independent applications |
| --- | --- | --- |
| Problem definition, ensemble inputs, integration, measurement, retention and diagnostics. Time protocols, reusable ensemble generation and stiff integration are development goals. | Plotting recipes, specialized sampling backends and model exchange. XPP and AUTO workflows matter where collaborators need to move from a sweep to detailed analysis. | Interactive exploration such as Gridtool, rendering and persistent model databases. These should be possible through the public API. |

**Applications are separate projects.** Gridtool will have its own repository. clODE plans cover only [what applications need from it](plans/applications.md).

Prefer established packages for work outside the solve, such as sampling designs and automatic differentiation. Feature detection and the methods it runs beside belong in clODE.

Promote a repeated need into the library when it governs how a problem is solved or how results must be interpreted. Keep installation small. See [architecture](architecture.md) for current support and the [roadmap](roadmap.md) for proposals.
