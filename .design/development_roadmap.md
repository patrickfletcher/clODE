# Development direction

The [principles](reference/project_principles.md) set the research priorities. The [current task](next_pr.md) identifies the next comparison. The stages below explain dependencies and choices. They carry no release dates.

## Learn from small workflows

Start with the [existing package](package_state.md). Choose examples by trying them. A useful case teaches a research task, exposes an error that would otherwise look plausible, or does both. A second, contrasting case can reveal whether an apparent need is specific to one model. Choose a public example only after checking its scientific interpretation and reproduction cost.

## Design the solve around the result

An ensemble member may need a final state, diagnostics, measurements and selected trajectory coordinates from the same run. Specify what should be requested, retained, transferred and reported across the three simulators. Distinguish the state needed for integration from fields saved for the caller. Include [early stops, time chunks and memory limits](reference/chunked_execution_audit.md) in that design.

**Proposed comparison.** Use the existing paths as controls for a small fixed-step prototype. Compare final state alone, trajectories, features and an event with a selected trace. Check member order, fields, state, `tf`, stop reasons, accepted steps and continuation. Measure build and execution costs, memory, register pressure where available and readback. Preserve full-output defaults.

- A shared accepted-step loop could prevent rules from drifting between kernels. Specialized builds could keep the simplest path inexpensive. A common interface still allows separate launches for initialization or warmup.
- If sharing the loop increases costs or constrains observers, share narrower operations. [Selective threshold outputs](reference/observer_readout_audit.md#selective-threshold-outputs) give a smaller comparison with measurable storage savings.

Extend a promising design to adaptive retries, persistent observers and stochastic streams in tested increments. Choose the implementation after comparison.

## Make larger studies reproducible

- Carry member identity from a named grid or paired sample through a map, diagnostics and replay. Extend generation to repeated settings, Latin hypercubes and low-discrepancy designs. Add explicit member batches where device allocations limit the study.
- Support transient, calibration and measurement intervals, timed parameter changes and forced systems. Preserve physical time unless the experiment calls for a reset. An integration pause should have no scientific effect. A transient alone cannot establish independence from initial conditions.

## Broaden the numerical range

Compare method definitions, low-storage implementations and step-size control alongside the output work. The integration design must allow failed trials, retries and method-specific state. Use established tableaux to check coefficients. Hold the method fixed when testing a controller and compare work at matched achieved accuracy.

Stiff problems are a core goal. Test Jacobians and small linear solves before evaluating a linearly implicit stepper. A fully implicit path also needs nonlinear convergence and failure rules. Measure accuracy, failures and device cost on mixed ensembles. New methods can proceed independently of sampling and plotting.

## Extend analysis and exchange where needed

Use retained event states to explore return maps. Let repeated scientific needs guide new on-device measurements and later user-defined observers. Jacobians and residual solves could support equilibria, nullclines or stability studies, each with separate validation.

Build on the existing XPP subset with checked model import and exchange. Verify equations, defaults, units and trajectories before attempting a handoff for branch continuation. Use external applications to test whether a headless script can reproduce a selected result without private buffers.

[Open questions and experiments](ideas.md)
