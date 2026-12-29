# Working on clODE

clODE combines ensemble simulation with on-device analysis of dynamical systems. Start with the question you need to answer. For a local fix, go straight to the affected code and its tests.

| Question | Start here |
| --- | --- |
| What belongs in the library? | [Research goals, tradeoffs and boundaries](principles.md) |
| What does this checkout support and where is it implemented? | [Capabilities, ownership and compatibility](architecture.md) |
| Which problems are we working on? | [Research uses and priorities](roadmap.md#current-focus) and [work we can start](roadmap.md#development-direction) |
| Where do I put an uncommitted idea? | [Open questions](ideas.md) or the [inbox](ideas.md#inbox) |
| Which guidance needs updating? | [Where to record a change](MAINTENANCE.md#what-to-update), [writing for users](MAINTENANCE.md#writing-for-users) and [agent instructions](MAINTENANCE.md#agent-guidance) |

## Taking on a change

| Kind of work | Where to start |
| --- | --- |
| Small fix | Make the change and check the result. For example, [explain blank cells in the spike map](roadmap.md#inspect-a-run-and-adjust-the-limits) using existing diagnostics. |
| Implementation choice | Compare a prototype with the current code. Can the [unified solver](roadmap.md#design-the-solve-around-the-result) collect events and traces together without slowing down a final-state solve? |
| Public API or defaults | Show the calls a researcher would write, the results they would see and what happens to existing scripts. Discuss the tradeoff with affected users before settling it. |

## Technical references

| Question | Read |
| --- | --- |
| Which ensemble member does this value describe? | [OpenCL memory layout, transfers and safe readback](reference/opencl.md) |
| What happens after a stop, reset or another call? | [Time, state and continuation](reference/continuation.md) |
| What triggered an event and what was measured? | [Observers, event placement and retained results](reference/observers.md) |
| Could rounding change the result? | [Solver arithmetic, time and reductions](reference/numerics.md) |
| What evidence would support this change or claim? | [Numerical checks, reproducibility and paper evidence](reference/validation.md) |

See the [user guides](../docs/index.md) for supported workflows, [test selection](../test/README.md) for commands and [Contributing](../CONTRIBUTING.md) for setup and releases. Use [Git history](MAINTENANCE.md#recovering-history) for earlier decisions.
