# Development roadmap

## Current focus

**Try one research workflow with the released API.** What must a researcher be able to request from an ensemble solve, and how can we check the answer? The model and eventual tutorial remain open.

1. Pick a recurring task and a plausible wrong answer, such as a map cell attributed to the wrong member or an incomplete interval reported as a measurement.
2. Run the smallest headless calculation that distinguishes the outcomes. Record inputs, method, precision, device, observation window and retained fields. Check the relevant member, time, status and measurement against an [independent reference](reference/validation.md).
3. Explain how a colleague would use the result. Identify any missing information, unnecessary output or need to rerun. Distinguish inspecting a captured trajectory from simulating it again.

**Stop when** a reader can reproduce and interpret the result or reproduce a specific obstacle. Decide whether to keep a regression, a tutorial, both or neither. Recommend one follow-up. A documentation change may suffice. Check a proposed interface against a second, contrasting workflow before committing to it. Leave API changes, kernel rewrites and solver development outside this trial.

## Development direction

Use the [principles](principles.md) to judge the proposals below against the [current architecture](architecture.md). The order reflects dependencies. Numerical work can proceed alongside the output design. Keep uncommitted possibilities in [open questions](ideas.md).

## Design the solve around the result

An ensemble member may need a final state, diagnostics, measurements and selected trajectory coordinates from the same run. Specify what the caller requests, what the solver needs internally and what gets saved, transferred and reported. Preserve the three entry points and full-output defaults.

**Proposed comparison.** Start with a small fixed-step prototype. Use the existing paths as controls. Compare final state alone, trajectories, features and an event with a selected trace. Check member order, fields, state, `tf`, stop reasons, accepted steps and continuation. Measure build and execution time, memory, writes, readback and register pressure where available.

A common loop could keep accepted-step rules consistent across kernels. Specialized builds could keep the simplest path inexpensive. Separate initialization and warmup launches remain possible. If sharing a loop adds costs or constrains observers, share narrower operations. Extend a promising design to adaptive retries, persistent observers and stochastic streams in tested increments.

### Selective threshold outputs

A smaller experiment could establish the value of selection first. Compare both [threshold detectors](reference/observers.md#returned-fields) with their full output. Keep family-specific configuration. Try three groups independently.

| Group | Candidate fields |
| --- | --- |
| Event geometry | Count, times and retained coordinates |
| Oscillation measures | Period, amplitude and maxima summaries |
| Trajectory summaries | State and auxiliary reductions and slope extrema |

Verify the schema, build key and persistent layout. Preserve internal counters and history even when omitting a field. Vary retained slots. Check no events, one event and excess events, including after continuation. Compare names, order, shapes, event meaning, stop times and results. Measure device savings directly. Slicing a host table cannot establish them. Extend selection only if the savings justify the builds and test combinations.

## Finish an ensemble run across launches

[Repeated calls today](reference/continuation.md) give each member another window. A proposed alternative would treat multiple launches as one experiment. Keep three decisions independent.

| Decision | Proposed behavior | Failure to guard against |
| --- | --- | --- |
| When is a member finished? | Use an absolute deadline, a cumulative event count or the first of both. Bound work for quiet members. Freeze finished and failed members with their attained time, count and reason. | Advancing a finished member again or waiting indefinitely for an event |
| When does control return? | Pause pending members after bounded time, work or a page of output. Resume from each attained endpoint. | Losing observer history, duplicating an event or shifting the sampling schedule |
| How many members fit? | Submit subsets when allocations require it. Restore results by [member identity](reference/opencl.md#member-indexing-and-device-layout). | Assuming device work-group scheduling reduces the buffers needed for a submitted ensemble |

Distinguish hard limits from resumable pauses. Decide how to handle fixed-step overshoot, simultaneous time and event completion, full storage and cancellation. Keep event goals independent of retained slots. Report partial results explicitly. A host loop with device-side active flags is one option to measure. Bound retries and detect lack of progress.

Preserve accepted state, physical time, step proposal, random stream, observer history and sampling phase. A storage pause should have no scientific effect. Test that claim before exposing an interface.

- Compare a single aligned fixed-step solve with unequal chunks. Include an early event, one at a join, a quiet member and a failure. Check counts, event times, states and stop reasons.
- With `nout=3`, splitting eight steps after step four should preserve samples 0, 3 and 6. [Ordinary calls](../docs/continuation.md#trajectory-windows) restart the stride.
- Check adaptive error against a reference because a shorter window can change the mesh. For seeded stochastic tests specify the step schedule and mapping from members to streams.
- Repeat on a rectangular grid with an uneven last batch. Compare results, memory, readback, rebuilds and time to a valid measurement.

## Make larger studies reproducible

- Carry member identity from a named grid or paired sample through a map, diagnostics and replay. Extend ensemble generation to repeated settings, Latin hypercubes and low-discrepancy designs as workflows require.
- Support transient, calibration and observation intervals, timed parameter changes and forced systems. Preserve physical time unless a reset is intended. A transient alone cannot establish independence from initial conditions.

## Broaden the numerical range

Compare method definitions, low-storage implementations and step-size control alongside the output work. The integration design must allow failed trials, retries and method-specific state. Use established tableaux to check coefficients. Hold the method fixed when testing a controller and compare work at matched achieved accuracy.

Stiff problems are a core goal. Test Jacobians and small linear solves before evaluating a linearly implicit stepper. A fully implicit path also needs nonlinear convergence and failure rules. Measure accuracy, failures and device cost on mixed ensembles. New methods can proceed independently of sampling and plotting.

## Extend analysis and exchange where needed

Use retained event states to explore return maps. Let repeated scientific needs guide new on-device measurements and later user-defined observers. Jacobians and residual solves could support equilibria, nullclines or stability studies, each with separate validation.

Build on the existing XPP subset with checked model import and exchange. Verify equations, defaults, units and trajectories before attempting a handoff for branch continuation. Use external applications to test whether a headless script can reproduce a selected result without private buffers.
