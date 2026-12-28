# Working on clODE

clODE combines ensemble simulation with on-device analysis of dynamical systems. Start with the question you need to answer. For a local fix, go straight to the affected code and its tests.

| Question | Start here |
| --- | --- |
| What belongs in the library? | [Research goals, tradeoffs and boundaries](principles.md) |
| What does this checkout support and where is it implemented? | [Capabilities, ownership and compatibility](architecture.md) |
| What should we try next and when do we stop? | [Current focus](roadmap.md#current-focus) and [development direction](roadmap.md#development-direction) |
| Where do I put an uncommitted idea? | [Open questions](ideas.md) or the [inbox](ideas.md#inbox) |
| Which guidance needs updating? | [Where to record a change](MAINTENANCE.md#what-to-update), [writing for users](MAINTENANCE.md#writing-for-users) and [agent instructions](MAINTENANCE.md#agent-guidance) |

## Technical references

| Question | Read |
| --- | --- |
| Which ensemble member does this value describe? | [OpenCL memory layout, transfers and safe readback](reference/opencl.md) |
| What happens after a stop, reset or another call? | [Time, state and continuation](reference/continuation.md) |
| What triggered an event and what was measured? | [Observers, event placement and retained results](reference/observers.md) |
| Could rounding change the result? | [Solver arithmetic, time and reductions](reference/numerics.md) |
| What evidence would support this change or claim? | [Numerical checks, reproducibility and paper evidence](reference/validation.md) |

See the [user guides](../docs/index.md) for supported workflows, [test selection](../test/README.md) for commands and [Contributing](../CONTRIBUTING.md) for setup and releases. Use [Git history](MAINTENANCE.md#recovering-history) for earlier decisions.
