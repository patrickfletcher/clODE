# Roadmap

What we're working on, what comes next and what each job waits for. Read [current focus](#current-focus), then the [stream](#work-streams) you need. [Known issues](known-issues.md) lists bugs and limits, [decisions](decisions.md) what is open, settled or parked, and [ideas](ideas.md) everything else.

**Scope is not settled yet.** Expect *Next* and *Later* to change once the [ideas](ideas.md) have been reviewed.

## Current focus

clODE is developed first for the research of its developers and their collaborators. [Gridtool](plans/applications.md#gridtool), a separate project, will help identify what the API needs.

1. **Fix what is wrong today.** Shared noise paths, blow-ups reported as complete, time means that use the end of each step and translated models that compute something else can mislead someone now. Most fixes are small. [Known issues](known-issues.md#index) lists them with their causes, and [fix together](#fix-together) groups them.
2. **Understand the kernels.** Learn what final state, features and traces can share, and what each choice costs to build and run.
3. **Settle the API and remove the old adapters.** Do it early, in one planned release, and test it with projects that depend on clODE.
4. **Build on that.** Longer runs, better methods and new measurements should then add options without breaking calls.

**What deserves to go early?** A job that fixes wrong answers, that would break people's scripts if done later, or that several other jobs wait on.

**Fix, or guard and wait?** Fix a defect now when the fix survives any redesign and needs no decision. When a planned redesign would remove the defect by construction, add a guard and a regression test now and leave the rewrite to the redesign. The test then becomes its acceptance test.

### Fix together

Bugs are tracked here and nowhere else on this page. Those that share a layer, a cause or a test are cheaper to fix in one pass. Most batches are small. F and G are medium. *Needs a yes* means a [clear answer](decisions.md#clear-answers) is waiting for agreement.

| Batch | Bugs | State | Why together, and what a kernel redesign changes |
| --- | --- | --- | --- |
| **A. Check settings first** | [Time spans and steps](known-issues.md#invalid-time-and-step-settings-are-accepted), [tolerances](known-issues.md#adaptive-error-control-can-switch-off), [observer edits](known-issues.md#observer-edits-are-not-checked), [conflicting settings](known-issues.md#conflicting-settings-are-ignored-silently), [ensemble edits](known-issues.md#ensemble-rules-are-loose) | First three ready. The rest need a yes, and a [decision](decisions.md#ensemble-sizes-and-shapes) on which ensemble edits raise. | Python only. Apply an edit only after it validates. A redesign changes nothing. |
| **B. Copies and memory** | [Shared problem and arrays](known-issues.md#two-simulators-can-share-one-problem), [trace storage](known-issues.md#trajectories-reserve-1000000-samples-per-member), [results through lists](known-issues.md#results-pass-through-python-lists), [stale executor traces](known-issues.md#a-trace-stays-readable-at-executor-level-after-set_tspan) | Last two ready. The rest need a yes. | Python only. One result per solve would remove the returned arrays, not the shared problem. |
| **C. Keep all of a member's state** | [Noise after a settings edit](known-issues.md#editing-settings-between-noisy-windows-changes-the-noise-path), [stochastic warmup](known-issues.md#stochastic-warmup-replays-state-but-not-history), [event goals](known-issues.md#an-event-goal-works-once), [stale history](known-issues.md#transient-between-features-calls-leaves-stale-event-history), [new parameters](known-issues.md#new-parameters-keep-the-last-state-and-reset-every-clock) | First two ready. The rest wait for decisions on [goals](decisions.md#event-goals-across-calls), [observers](decisions.md#observers-after-a-transient) and [starting state](decisions.md#where-a-new-ensemble-starts). | Define one snapshot of [everything a call continues from](reference/continuation.md#what-continues), and write the continuation tests first. Pieces, batches and replay need the same snapshot. |
| **D. Seeding** | [Shared paths](known-issues.md#different-seeds-share-noise-paths), [seed after a resize](known-issues.md#a-seed-is-lost-when-the-ensemble-is-resized), [polar NaN](known-issues.md#polar-noise-can-draw-nan) | Ready | One [hash of seed and member ID](plans/random-numbers.md#1-fix-seeding) fixes the first two. The third is one line in a kernel. |
| **E. Small kernel fixes** | [`local_max` index](known-issues.md#local_max-follows-the-wrong-variable-with-legacy-settings), [Schmitt gate](known-issues.md#the-absolute-schmitt-range-gate-can-lose-an-event), [stepper macros](known-issues.md#model-names-clash-with-stepper-macros), [included headers](known-issues.md#a-changed-header-is-not-noticed), [struct order](known-issues.md#struct-order), [offsets and tables](plans/kernels.md#offsets-and-parameter-tables), [Intel CPU crash](known-issues.md#the-intel-cpu-can-crash-on-a-feature-launch) | First five ready. Explore the last two. | Add one test that builds every stepper with every observer. A shared loop moves this code but keeps its rules. |
| **F. Measurements** | [Blow-ups](known-issues.md#a-blow-up-can-be-reported-as-completed), [placeholder extremes](known-issues.md#placeholder-extremes-are-returned), [calibration](known-issues.md#normalized-calibration-status-is-invisible), [time means](known-issues.md#time-means-use-the-end-of-each-step), [far spans](known-issues.md#a-span-far-from-zero-loses-its-small-endpoint), [event times](known-issues.md#event-times-are-less-accurate-than-the-state) | First two ready. Calibration needs a yes. Explore [time means](plans/numerics.md#time-means). The last two can wait. | Each changes results. Finish before the solve loop moves, so it is written once. |
| **G. Translation** | [Translated models](known-issues.md#translated-models-can-compute-something-else), [host functions](known-issues.md#python-functions-differ-from-the-device) | Integer division in Python models is ready. XPP can wait. | Use one [typed-arithmetic rule](plans/models.md#translation-traps). |
| **H. Examples and packaging** | [Examples and tests](known-issues.md#examples-and-tests) | Ready | No risk to results |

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

New work, tracked here and nowhere else. Bugs are [above](#fix-together). Linked plans hold the detail. When a job is done, remove its row and update the jobs that waited for it.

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
| **Next** | Offer features and traces from one public call | Medium | [Decide](decisions.md#one-call-for-several-outputs) |
| **Later** | Save only chosen variables, for chosen members | Medium | Waits for the new design |
| **Later** | Output at requested times | Medium | Waits for the new design |

### Kernels and compilation

Know what we compile, what can be reused and what it costs. [Plan](plans/kernels.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | [Share compiled programs between simulators](plans/kernels.md#sharing-programs-between-simulators). Each simulator owns its context, so this needs a shared context or a reloaded binary. | Medium | Explore |
| **Next** | Keep compiled programs between Python sessions | Small | Explore |
| **Next** | Measure build time, registers and memory for each method and observer | Medium | Explore |
| **Next** | Decide what is fixed at build time and what can be linked or generated | Medium | Waits for the measurements |

### API and defaults

Clear calls, sensible defaults and no hidden failures. [Plan](plans/api.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | Choose the small defaults | Small | Decide on [early stops](decisions.md#members-that-stop-early), [default limits](decisions.md#default-limits) and [starting state](decisions.md#where-a-new-ensemble-starts) |
| **Next** | List [the adapters to remove](plans/api.md#adapters-to-remove), their replacements and who uses them | Small | Ready |
| **Next** | Settle where settings live and what a solve returns | Medium | Decide on [results](decisions.md#what-a-solve-returns), [their shape](decisions.md#shape-of-a-single-member-result) and [method settings](decisions.md#settings-for-one-method) |
| **Next** | Release the new API without the adapters | Large | Waits for those choices |

### Long and large runs

See how a run is going, stop it and keep the work already done. [Plan](plans/long-runs.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | Add a helper that runs in pieces, with progress and cancel. It should also stop [decimal windows](known-issues.md#splitting-a-fixed-step-run-at-decimal-times-overshoots) from overshooting. | Medium | [Decide](decisions.md#a-helper-for-long-runs) how it looks |
| **Next** | Leave finished members alone, so pieces work with an event goal | Medium | Waits for the new kernel design |
| **Next** | Split an ensemble into batches that fit in memory | Medium | Waits for [seeding](#fix-together). Batches also need [global member IDs and a way to merge results](plans/long-runs.md). |
| **Later** | Stream trace pages and overlap copies | Large | Waits for pieces |

### Numerical methods

Go beyond basic explicit methods, tested on standard published problems. [Plan](plans/numerics.md)

| | Job | Size | State |
| --- | --- | --- | --- |
| **Now** | Add standard test problems and record how today's methods do | Medium | Ready |
| **Next** | Compare step-size controllers | Medium | Waits for the test problems |
| **Next** | Try one stabilized explicit and one linearly implicit method | Large | Explore, after the test problems |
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
| **Next** | [Show how a little noise blurs a feature](plans/random-numbers.md#show-what-noise-does) | Small | Waits for [seeding](#fix-together) |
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
| **Next** | [Add the missing tests](known-issues.md#gaps-in-the-tests) | Medium | Ready |
| **Next** | Tidy CI and release files: pin the remaining actions, scope `draft_pdf.yml` permissions, add Dependabot and drop the stale `pyopencl-backend` trigger | Small | Ready |
| **Later** | Submit a short [JOSS paper](reference/validation.md#evidence-for-a-paper), after adding `CITATION.cff` and `CODE_OF_CONDUCT.md` and correcting the paper's date, institute name and spelling of clODE | Medium | Waits for the new API |
