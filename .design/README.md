# Working on clODE

clODE combines ensemble simulation with on-device analysis of dynamical systems. For a local fix, go straight to the affected code and its tests.

**Read one section, not the whole page.** Every bug, open decision and stream has its own heading. Start from the kind of task you have and stop when you can do it.

## Taking on a task

| Task | Read | You're done when |
| --- | --- | --- |
| **Fix a bug** | Its [known issue](known-issues.md#index), then the design home listed for its area | A [test](MAINTENANCE.md#known-issues-and-their-tests) that failed now passes and the entry is gone |
| **Do a job from the roadmap** | Its row in the [stream](roadmap.md#work-streams), what that row links to and [what touches what](roadmap.md#what-touches-what) | The row is gone and the jobs that waited for it are updated |
| **Make a decision** | Its entry in [decisions](decisions.md#open). For a public call, try it on [real uses](plans/api.md#try-every-design-on-real-uses). | It is in [settled](decisions.md#settled) and the work it blocked is Ready |
| **Explore a question** | Its [plan](plans/) | The plan recommends something. Write the question before you start. |
| **Add an idea** | The [inbox](ideas.md#inbox) | It is written down. Nobody has to act on it. |

Choosing what to do next? Start with [current focus](roadmap.md#current-focus). When you finish, check [what to update](MAINTENANCE.md#what-to-update).

## Pages

There are two kinds, and the difference keeps these notes small.

### Technical references

**Lasting** pages say what is true and what a change must keep, whatever the design. They change with the code. Read the one that matches your change.

| Question | Page |
| --- | --- |
| What belongs in the library? | [Research goals, tradeoffs and boundaries](principles.md) |
| What does this checkout support and where is it implemented? | [Capabilities, ownership and compatibility](architecture.md) |
| Which ensemble member does this value describe? | [OpenCL memory layout, transfers and safe readback](reference/opencl.md) |
| Could rounding or the step change the result? | [Solver arithmetic, time and reductions](reference/numerics.md) |
| What happens after a stop, reset or another call? | [Time, state and continuation](reference/continuation.md) |
| What triggered an event and what was measured? | [Observers, event placement and retained results](reference/observers.md) |
| What evidence would support this change or claim? | [Numerical checks, reproducibility and paper evidence](reference/validation.md) |

### Unfinished work

**Working** pages hold what isn't done. Every entry has a way out, so they shrink as work gets finished.

| Page | Holds | An entry leaves when |
| --- | --- | --- |
| [Roadmap](roadmap.md) | Bugs to fix together, new jobs, their order and state | The job is done |
| [Known issues](known-issues.md#index) | Bugs and limits we can reproduce | The fix and its test are merged |
| [Decisions](decisions.md) | What is open, settled or parked | The code and a lasting page reflect it |
| [Plans](plans/) | How one stream will be built and checked | The stream is done |
| [Ideas](ideas.md) | Anything nobody has taken up, and unconfirmed reports | It moves to a page above, or the user cuts it |

Applications such as Gridtool have their own repositories. Only [what they need from clODE](plans/applications.md) is planned here.

See the [user guides](../docs/index.md) for supported workflows, [test selection](../test/README.md) for commands and [Contributing](../CONTRIBUTING.md) for setup and releases. Use [Git history](MAINTENANCE.md#recovering-history) for earlier decisions.
