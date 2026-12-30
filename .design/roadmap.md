# Roadmap

What we're working on, what comes next and what each job waits for. [Known issues](known-issues.md) lists bugs and limits. [API design](api.md) holds the choices that affect calls and results. [Ideas](ideas.md) collects everything else.

**Scope is not settled yet.** We are gathering [all the ideas](ideas.md) before deciding what to keep, park or cut. Expect *Next* and *Later* to change after that review.

## Current focus

clODE is developed first for the research of its developers and their collaborators. [Gridtool](plans/applications.md#gridtool), a separate project, will help identify what the API needs.

1. **Fix what is wrong today.** Shared noise paths, blow-ups reported as complete, time means that use the end of each step and translated models that compute something else can mislead someone now. Most fixes are small. [Known issues](known-issues.md#index) lists them with their causes, and [fix together](#fix-together) groups them.
2. **Understand the kernels.** Learn what final state, features and traces can share, and what each choice costs to build and run.
3. **Settle the API and remove the old adapters.** Do it early, in one planned release, and test it with projects that depend on clODE.
4. **Build on that.** Longer runs, better methods and new measurements should then add options without breaking calls.

**What deserves to go early?** A job that fixes wrong answers, that would break people's scripts if done later, or that several other jobs wait on.

**Fix, or guard and wait?** Fix a defect now when the fix survives any redesign and needs no decision. When a planned redesign would remove the defect by construction, add a guard and a regression test now and leave the rewrite to the redesign. The test then becomes its acceptance test.

### Fix together

Defects that share a layer, a cause or an acceptance test are cheaper to fix in one pass. Each batch names the [known issues](known-issues.md#index) it covers. Status stays in the [work streams](#work-streams).

| Batch | Covers | Why together | If the kernels are redesigned |
| --- | --- | --- | --- |
| **A. Validate at the boundary** | Invalid [time spans and steps](known-issues.md#invalid-time-and-step-settings-are-accepted), [tolerances](known-issues.md#adaptive-error-control-can-switch-off), [conflicting settings](known-issues.md#conflicting-settings-are-ignored-silently), [ensemble rules](known-issues.md#ensemble-rules-are-loose), [observer edits](known-issues.md#observer-edits-are-not-checked) | Python only, no kernel change. A setter applies an edit only after it validates. Two rows need an [open decision](api.md#open). | Unchanged |
| **B. Ownership and copies** | [Shared problem and internal arrays](known-issues.md#two-simulators-can-share-one-problem), [results through lists](known-issues.md#results-pass-through-python-lists) | Python only. | One result object per solve removes the returned arrays, but the shared problem remains. |
| **C. Member state is complete** | [Noise path after a settings edit](known-issues.md#editing-settings-between-noisy-windows-changes-the-noise-path), [stale history after `transient()`](known-issues.md#transient-between-features-calls-leaves-stale-event-history), [stochastic warmup](known-issues.md#stochastic-warmup-replays-state-but-not-history), [event goal](known-issues.md#an-event-goal-works-once), [new parameters](known-issues.md#new-parameters-keep-the-last-state-and-reset-every-clock), [decimal windows](known-issues.md#splitting-a-fixed-step-run-at-decimal-times-overshoots) | Each loses or mixes part of a member's state between calls. Define one per-member snapshot of everything a call continues from ([what continues](reference/continuation.md#what-continues)), and write the continuation tests first. | The snapshot is also what pieces, batches and replay need. The tests carry over. |
| **D. Seeding** | [Shared paths](known-issues.md#different-seeds-share-noise-paths), [seed after a resize](known-issues.md#a-seed-is-lost-when-the-ensemble-is-resized), [polar NaN](known-issues.md#polar-noise-can-draw-nan) | One hash of seed and member ID fixes the first two. The third is a one-line kernel fix. | A counter-based generator would replace the generator, not the member ID rule. |
| **E. Kernel hygiene** | [Stepper macros](known-issues.md#model-names-clash-with-stepper-macros), [header hashing](known-issues.md#a-changed-header-is-not-noticed), [struct order](known-issues.md#struct-order), [Schmitt gate](known-issues.md#the-absolute-schmitt-range-gate-can-lose-an-event), [`local_max` index](known-issues.md#local_max-follows-the-wrong-variable-with-legacy-settings), `size_t` offsets | Small and local. Follow the [numerical safeguards](reference/numerics.md). Add one test that builds every stepper with every observer. | A shared loop moves the code but keeps these rules. |
| **F. Numerics and measurement choices** | [Time means](known-issues.md#time-means-use-the-end-of-each-step), [blow-up checks](known-issues.md#a-blow-up-can-be-reported-as-completed), [placeholder extremes](known-issues.md#placeholder-extremes-are-returned), [calibration status](known-issues.md#normalized-calibration-status-is-invisible), [event-time accuracy](known-issues.md#event-times-are-less-accurate-than-the-state), [far spans](known-issues.md#a-span-far-from-zero-loses-its-small-endpoint) | Each changes results and waits for a decision or a cost measurement. | Settle these before the loop moves, so it is written once. |
| **G. Translation** | [Integer division, literals and builtins](known-issues.md#translated-models-can-compute-something-else), [host functions](known-issues.md#python-functions-differ-from-the-device) | Share one typed-arithmetic rule. Fix the Python path's integer division now and leave XPP for later. | A [shared model representation](plans/models.md#a-shared-model-representation) removes the rest by construction. |
| **H. Docs, tests and release** | [Examples and tests](known-issues.md#examples-and-tests) | No code risk. | Unchanged |

## What touches what

Check this before running two jobs side by side. Two jobs that change the same column are easier one after the other.

| Stream | Calls and settings | Results | Solve loop | Steppers | Building and buffers |
| --- | --- | --- | --- | --- | --- |
| One solver | Changes | Changes | Changes | | Changes |
| Kernels and compilation | | | May reorganize | May reorganize | Changes |
| API and defaults | Changes | Changes | | Blow-up check | Faster return |
| Long and large runs | Adds | Adds partial results | Changes | | Changes |
| Numerical methods | Adds method settings | | If a controller keeps history | Changes | If a controller keeps history |
| Measurements | Adds | Adds fields | Goal and history rules | | Observer state layout |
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
| **Now** | Compare ways to organize the kernels, with a small RK4 prototype. Include [one object that owns several kernels](plans/unified-solver.md#one-object-that-owns-several-kernels). | Medium | Explore |
| **Next** | Move the existing solves onto the chosen design | Large | Waits for the comparison |
| **Next** | Offer features and traces from one public call | Medium | [Decide](api.md#open) |
| **Later** | Save only chosen variables, for chosen members | Medium | Waits for the new design |
| **Later** | Output at requested times | Medium | Waits for the new design |

### Kernels and compilation

Know what we compile, what can be reused and what it costs. [Plan](plans/kernels.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | [Prefix the stepper macros](known-issues.md#model-names-clash-with-stepper-macros) and [hash the headers a model includes](known-issues.md#a-changed-header-is-not-noticed) | Small | Ready |
| **Now** | [Share compiled programs between simulators](plans/kernels.md#sharing-programs-between-simulators). Each simulator owns its context, so this needs a shared context or a reloaded binary. | Medium | Explore |
| **Next** | Match the host's observer struct fields to the kernels, and test the offsets | Small | Ready |
| **Next** | [Find why a 256-member absolute threshold crashes on the Intel CPU](known-issues.md#the-intel-cpu-can-crash-on-a-feature-launch) | Small | Explore |
| **Next** | Use `size_t` offsets and `__global const` parameter tables, after testing the boundaries on a strict device | Small | Explore |
| **Next** | Keep compiled programs between Python sessions | Small | Explore |
| **Next** | Measure build time, registers and memory for each method and observer | Medium | Explore |
| **Next** | Decide what is fixed at build time and what can be linked or generated | Medium | Waits for the measurements |

### API and defaults

Clear calls, sensible defaults and no hidden failures. [API design](api.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | [Report a blow-up in fixed-step solves](known-issues.md#a-blow-up-can-be-reported-as-completed) | Small | Ready |
| **Now** | Reject invalid [time spans and step sizes](known-issues.md#invalid-time-and-step-settings-are-accepted) and [tolerances](known-issues.md#adaptive-error-control-can-switch-off) | Small | Ready |
| **Now** | [Copy the problem into each simulator](known-issues.md#two-simulators-can-share-one-problem) and stop returning internal arrays | Small | [Decide](api.md#open) whether to copy or return read-only views |
| **Now** | Write the [ensemble resize and broadcast rules](known-issues.md#ensemble-rules-are-loose), then apply a setter only after it validates | Small | [Decide](api.md#open) |
| **Now** | [Return results without building Python lists](known-issues.md#results-pass-through-python-lists) | Small | Ready |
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
| **Next** | Split an ensemble into batches that fit in memory | Medium | Waits for the seeding fix. Batches also need [global member IDs and a way to merge results](plans/long-runs.md). |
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
| **Now** | [Count `local_max` on its own variable](known-issues.md#local_max-follows-the-wrong-variable-with-legacy-settings) and [keep the Schmitt gate from blocking transitions](known-issues.md#the-absolute-schmitt-range-gate-can-lose-an-event) | Small | Ready |
| **Now** | [Choose how time means are computed](known-issues.md#time-means-use-the-end-of-each-step) | Medium | [Decide](api.md#open) |
| **Now** | Choose whether an event goal is a total or per call, and when `transient()` resets an observer ([stale history](known-issues.md#transient-between-features-calls-leaves-stale-event-history), [goal](known-issues.md#an-event-goal-works-once)) | Small | [Decide](api.md#open) |
| **Next** | Return [NaN extremes](known-issues.md#placeholder-extremes-are-returned) when no sample arrived, and report whether an [observer calibration](known-issues.md#normalized-calibration-status-is-invisible) completed | Small | [Decide](api.md#open) the status field |
| **Next** | Build a return map from saved crossing states | Small | Ready |
| **Later** | [Custom event detectors in Python (#45)](https://github.com/patrickfletcher/clODE/issues/45) | Large | Explore, after the new kernel design |

### Random numbers and sampling

Make noise reproducible for each member, using established libraries. [Plan](plans/random-numbers.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | [Give each member its own noise path and keep the seed after a resize](plans/random-numbers.md#1-fix-seeding) | Small | Ready |
| **Now** | [Keep prepared noise through settings edits and calibration, and reject a zero polar draw](plans/random-numbers.md#4-keep-noise-through-other-changes) | Small | Ready |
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
| **Now** | [Make translated models compute what they say](plans/models.md#translation-traps) | Medium | Ready |
| **Next** | [Which formats and frameworks to support](plans/models.md#which-formats-and-frameworks) for input and output | Medium | Explore |
| **Next** | Whether [a shared model representation](plans/models.md#a-shared-model-representation) would help kernels, numerics and import | Medium | Explore |
| **Later** | Finish or improve XPP import. A Lark-based parser is one option. | Medium | Waits for the first question |

### Tests, docs and paper

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | [Repair or retire the examples that fail, print stale advice or are unfinished](known-issues.md#examples-and-tests) | Small | Ready |
| **Now** | [Fix the source distribution's test files](known-issues.md#examples-and-tests) | Small | Ready |
| **Next** | [Add the missing tests](reference/validation.md#gaps-in-the-tests), starting with a mean against an exact integral | Medium | Ready |
| **Next** | [Run the executor tests in a named bundle](known-issues.md#examples-and-tests) | Small | Ready |
| **Next** | Tidy CI and release files: pin the remaining actions, scope `draft_pdf.yml` permissions, add Dependabot and drop the stale `pyopencl-backend` trigger | Small | Ready |
| **Later** | Submit a short [JOSS paper](reference/validation.md#evidence-for-a-paper), after adding `CITATION.cff` and `CODE_OF_CONDUCT.md` and correcting the paper's date, institute name and spelling of clODE | Medium | Waits for the new API |
