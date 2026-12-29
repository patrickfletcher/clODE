# Working on clODE

clODE combines ensemble simulation with on-device analysis of dynamical systems. Start with the question you need to answer. For a local fix, go straight to the affected code and its tests.

| Question | Start here |
| --- | --- |
| What belongs in the library? | [Research goals, tradeoffs and boundaries](principles.md) |
| What does this checkout support and where is it implemented? | [Capabilities, ownership and compatibility](architecture.md) |
| What should I work on? | [Current focus](roadmap.md#current-focus), then [what is ready](roadmap.md#work-streams) and [what touches what](roadmap.md#what-touches-what) |
| What is broken or limited? | [Known issues](known-issues.md) |
| How should a call, result or default work? | [API design and open decisions](api.md) |
| What have we thought of so far? | [All the ideas](ideas.md), with an [inbox](ideas.md#inbox) for new ones |
| Is Gridtool part of clODE? | No. It will have its own repository. See [what applications need from clODE](plans/applications.md). |
| Which guidance needs updating? | [Where to record a change](MAINTENANCE.md#what-to-update), [writing for users](MAINTENANCE.md#writing-for-users) and [agent instructions](MAINTENANCE.md#agent-guidance) |

## Taking on a change

Sort it by what would settle it.

| Kind of work | What settles it | How to do it |
| --- | --- | --- |
| **Fix** | We already know the right answer | Pick a [known issue](known-issues.md). Write a test that fails, then fix it. |
| **Small choice** | Someone picks a default | Agree on a row in the [open decisions](api.md#open), then make the change. |
| **Exploration** | An answer to a question we can't choose on yet | Write the question first. Stop when you can recommend something. Record what you learned in the plan. |
| **API decision** | Example calls for real uses | Write the calls for [each use](api.md#try-every-design-on-real-uses). Check existing scripts and discuss with affected users. |
| **Idea** | Nothing yet | Keep it in [ideas](ideas.md). |

The [roadmap](roadmap.md#work-streams) marks each job Ready, Explore, Decide or Waits.

## Technical references

| Question | Read |
| --- | --- |
| Which ensemble member does this value describe? | [OpenCL memory layout, transfers and safe readback](reference/opencl.md) |
| What happens after a stop, reset or another call? | [Time, state and continuation](reference/continuation.md) |
| What triggered an event and what was measured? | [Observers, event placement and retained results](reference/observers.md) |
| Could rounding change the result? | [Solver arithmetic, time and reductions](reference/numerics.md) |
| What evidence would support this change or claim? | [Numerical checks, reproducibility and paper evidence](reference/validation.md) |

See the [user guides](../docs/index.md) for supported workflows, [test selection](../test/README.md) for commands and [Contributing](../CONTRIBUTING.md) for setup and releases. Use [Git history](MAINTENANCE.md#recovering-history) for earlier decisions.
