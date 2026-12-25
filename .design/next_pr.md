# Next task — try one research workflow

**Decision to inform.** What must a researcher be able to ask of an ensemble solve, and how can we tell that the answer is right? Use the released API first. The model and eventual tutorial remain open.

## A small trial

1. Pick one recurring task and one plausible wrong answer. A map cell attributed to the wrong member or an incomplete interval reported as a measurement would both qualify.
2. Run the smallest headless calculation that distinguishes the two outcomes. Record inputs, method, precision, device, observation window and what was saved. Check the relevant member, time, status and measurement against an analytic result or independent reference.
3. Explain the result as a colleague would use it. Identify any missing information, unnecessary output or need to rerun. Distinguish inspecting a captured trajectory from simulating it again.

## When to stop

- A reader can reproduce the calculation and explain which results are valid, or can reproduce the specific obstacle.
- State what deserves a regression test, a tutorial, both or neither. Discard a weak candidate. Avoid committing to a showcase.
- Recommend one follow-up based on the evidence. If an interface change looks useful, check the need against another workflow before specifying it.

A documentation improvement may suffice. If the obstacle is selective capture, compare the [broader output design](development_roadmap.md#design-the-solve-around-the-result) with the [threshold-only option](reference/observer_readout_audit.md#selective-threshold-outputs). Keep API changes, a kernel rewrite and new solvers outside this trial.
