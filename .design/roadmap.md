# Roadmap

What we're working on, what comes next and what each job waits for. [Known issues](known-issues.md) lists bugs and limits. [API design](api.md) holds the choices that affect calls and results. [Ideas](ideas.md) collects everything else.

**Scope is not settled yet.** We are gathering [all the ideas](ideas.md) before deciding what to keep, park or cut. Expect *Next* and *Later* to change after that review.

## Current focus

clODE is developed first for the research of its developers and their collaborators. [Gridtool](plans/applications.md#gridtool), a separate project, will help identify what the API needs.

1. **Fix what is wrong today.** Shared noise paths and blow-ups reported as complete can mislead someone now. Each fix is small.
2. **Understand the kernels.** Learn what final state, features and traces can share, and what each choice costs to build and run.
3. **Settle the API and remove the old adapters.** Do it early, in one planned release, and test it with projects that depend on clODE.
4. **Build on that.** Longer runs, better methods and new measurements should then add options without breaking calls.

**What deserves to go early?** A job that fixes wrong answers, that would break people's scripts if done later, or that several other jobs wait on.

## What touches what

Check this before running two jobs side by side. Two jobs that change the same column are easier one after the other.

| Stream | Calls and settings | Results | Solve loop | Steppers | Building and buffers |
| --- | --- | --- | --- | --- | --- |
| One solver | Changes | Changes | Changes | | Changes |
| Kernels and compilation | | | May reorganize | May reorganize | Changes |
| API and defaults | Changes | Changes | | Blow-up check | Faster return |
| Long and large runs | Adds | Adds partial results | Changes | | Changes |
| Numerical methods | Adds method settings | | If a controller keeps history | Changes | If a controller keeps history |
| Measurements | Adds | Adds fields | | | |
| Random numbers and sampling | Changes seeded results | | New generator only | Stochastic Euler | Generator state |
| Models and import | Adds formats | | | If it supplies Jacobians | Model source |

The solve loop is the busy one. The code that loads a member and steps it is written out separately in [transient](../clode/kernels/transient.cl), [trajectory](../clode/kernels/trajectory.cl), [features](../clode/kernels/features.cl) and [observer warmup](../clode/kernels/initializeObserver.cl). Sharing it first avoids making the same change four times.

## Work streams

This is the only place that tracks status. Linked plans hold the detail. When a job is done, remove its row and update the jobs that waited for it.

- **Size.** *Small* is one PR in one area. *Medium* needs a comparison or touches several areas. *Large* takes several PRs and a plan.
- **State.**
  - *Ready* can start now, and we know how to tell it worked.
  - *Explore* means we don't know enough yet. It ends with a short written answer, not a feature.
  - *Decide* means we know the options and someone has to choose.
  - *Waits* needs another job to finish first.

Use *Explore* when a job can't be described clearly yet.

### One solver

Get features, traces or both from the same steps. Save traces only for chosen members. [Plan](plans/unified-solver.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | Compare ways to organize the kernels, with a small RK4 prototype | Medium | Explore |
| **Next** | Move the existing solves onto the chosen design | Large | Waits for the comparison |
| **Next** | Offer features and traces from one public call | Medium | [Decide](api.md#open) |
| **Later** | Save only chosen variables, for chosen members | Medium | Waits for the new design |
| **Later** | Output at requested times | Medium | Waits for the new design |

### Kernels and compilation

Know what we compile, what can be reused and what it costs. [Plan](plans/kernels.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | Share compiled programs between simulators | Small | Ready |
| **Next** | Keep compiled programs between Python sessions | Small | Explore |
| **Next** | Measure build time, registers and memory for each method and observer | Medium | Explore |
| **Next** | Decide what is fixed at build time and what can be linked or generated | Medium | Waits for the measurements |

### API and defaults

Clear calls, sensible defaults and no hidden failures. [API design](api.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | [Report a blow-up in fixed-step solves](known-issues.md#a-blow-up-can-be-reported-as-completed) | Small | Ready |
| **Now** | [Return results without building Python lists](known-issues.md#limits-to-plan-around) | Small | Ready |
| **Now** | Choose the small defaults: early stops, trace storage, step limits, conflicting settings and starting state | Small | [Decide](api.md#open) |
| **Next** | List [the adapters to remove](api.md#adapters-to-remove), their replacements and who uses them | Small | Ready |
| **Next** | Settle where settings live and what a solve returns | Medium | [Decide](api.md#open) |
| **Next** | Release the new API without the adapters | Large | Waits for those choices |

### Long and large runs

See how a run is going, stop it and keep the work already done. [Plan](plans/long-runs.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | Add a helper that runs in pieces, with progress and cancel | Medium | [Decide](plans/long-runs.md#open-questions) how it looks |
| **Next** | Leave finished members alone, so pieces work with an event goal | Medium | Waits for the new kernel design |
| **Next** | Split an ensemble into batches that fit in memory | Medium | Waits for the seeding fix |
| **Later** | Stream trace pages and overlap copies | Large | Waits for pieces |

### Numerical methods

Go beyond basic explicit methods, tested on standard published problems. [Plan](plans/numerics.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | Add standard test problems and record how today's methods do | Medium | Ready |
| **Next** | Compare step-size controllers | Medium | Waits for the test problems |
| **Next** | Try one stabilized explicit and one linearly implicit method | Large | Explore |
| **Next** | Choose how a Jacobian reaches clODE from another package | Small | Explore |
| **Later** | Decide on fully implicit methods | Medium | Waits for those trials |

### Measurements

Ask new scientific questions on the device.

| | Job | Size | State |
| --- | --- | --- | --- |
| **Next** | Build a return map from saved crossing states | Small | Ready |
| **Later** | [Custom event detectors in Python (#45)](https://github.com/patrickfletcher/clODE/issues/45) | Large | Explore, after the new kernel design |

### Random numbers and sampling

Make noise reproducible for each member, using established libraries. [Plan](plans/random-numbers.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | [Give each member its own noise path and keep the seed after a resize](plans/random-numbers.md#1-fix-seeding) | Small | Ready |
| **Next** | [Show how a little noise blurs a feature](plans/random-numbers.md#show-what-noise-does) | Small | Waits for the seeding fix |
| **Later** | [Compare Philox with the current generator](plans/random-numbers.md#2-try-a-counter-based-generator) | Medium | Explore |
| **Later** | [Use SciPy's sampling designs in an example](plans/random-numbers.md#3-sample-parameters) | Small | Ready |

### Applications

Learn what clODE needs by writing small versions of real applications. The applications themselves live elsewhere. [Plan](plans/applications.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Next** | Write short scripts that behave like an explorer and a database | Medium | Ready |

### Models and import

Decide what to exchange with other tools, and what to do with a model before generating its kernel. [Plan](plans/models.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Next** | [Which formats and frameworks to support](plans/models.md#which-formats-and-frameworks) for input and output | Medium | Explore |
| **Next** | Whether [a shared model representation](plans/models.md#a-shared-model-representation) would help kernels, numerics and import | Medium | Explore |
| **Later** | Finish or improve XPP import. A Lark-based parser is one option. | Medium | Waits for the first question |

### Tests, docs and paper

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | [Update the spike-counting script, and repair or retire the sine example](known-issues.md#examples-and-tests) | Small | Ready |
| **Next** | [Run the executor tests in a named bundle](known-issues.md#examples-and-tests) | Small | Ready |
| **Later** | Submit a short [JOSS paper](reference/validation.md#evidence-for-a-paper) | Medium | Waits for the new API |
