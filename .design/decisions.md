# Decisions

Every choice that is [open](#open), [settled](#settled) or [parked](#parked). Each open one has its own heading, so link to that heading and read only the ones your task needs.

A choice belongs here when someone could make it today. A question that needs an experiment first stays in its plan: [how to organize the kernels](plans/unified-solver.md#ways-to-organize-the-kernels), [what to compile and reuse](plans/kernels.md#questions-to-answer), [how to compute a time mean](plans/numerics.md#time-means), and [which model formats](plans/models.md#which-formats-and-frameworks) and [representation](plans/models.md#a-shared-model-representation) to use.

## Open

Changes to defaults, event meaning or output shapes need agreement from the maintainers and affected users.

### Clear answers

One yes settles these. For each, today's behavior is silently wrong or wasteful, the change keeps every correct result, and no harder choice depends on it.

| Answer | Why it's clear |
| --- | --- |
| Copy the problem into each simulator. | Just reading one simulator's initial state [changes where the next one starts](known-issues.md#two-simulators-can-share-one-problem). Later edits to the original don't reach the device on their own, so nothing reliable depends on sharing. One test checks `sim.ivp is ivp` and has to change. |
| Return copies from the per-member getters. | `get_initial_state()` already does. A read-only view would break scripts that edit a result in place. |
| Check an ensemble edit before changing anything, and reject a size below 1. | A [rejected edit](known-issues.md#ensemble-rules-are-loose) should leave the simulator as it was. |
| Warn when a call gives `SolverParams` and a keyword it overrides. | The keyword [has no effect](known-issues.md#conflicting-settings-are-ignored-silently). `SolverParams` is documented to win, so an error would break existing calls. The question ends when `SolverParams` is [removed](plans/api.md#adapters-to-remove). |
| Without `max_store`, size a fixed-step trace from the time span, up to today's limit. Recompute it when the span changes. | [Same samples, less memory](known-issues.md#trajectories-reserve-1000000-samples-per-member). |
| Report each member's calibration status and time, next to `get_status()`. | A failed calibration [looks like a good measurement](known-issues.md#normalized-calibration-status-is-invisible). A new getter changes no existing result. |

### Real choices

Each group stands alone. A suggestion is a starting point, not an agreement.

| Group | Decisions | What an answer allows |
| --- | --- | --- |
| Checks and defaults | [Ensemble sizes and shapes](#ensemble-sizes-and-shapes), [where a new ensemble starts](#where-a-new-ensemble-starts), [members that stop early](#members-that-stop-early), [default limits](#default-limits) | The rest of [batch A](roadmap.md#fix-together) and the small defaults. Python only. |
| Measurements | [Event goals](#event-goals-across-calls), [observers after a transient](#observers-after-a-transient) | Part of [batch C](roadmap.md#fix-together). Answer these before the solve loop moves, so it is written once. |
| Long runs | [The helper](#a-helper-for-long-runs) | A first helper for runs without an event goal. It needs nothing else. |
| New API | [One call for several outputs](#one-call-for-several-outputs), [what a solve returns](#what-a-solve-returns), [shape of a single-member result](#shape-of-a-single-member-result), [settings for one method](#settings-for-one-method) | The release that [removes the old adapters](plans/api.md#adapters-to-remove). Try each on [real uses](plans/api.md#try-every-design-on-real-uses). |

### Ensemble sizes and shapes

- **Today.** Two grids of different shape but equal size [pair by position](known-issues.md#ensemble-rules-are-loose). When the size changes, inputs you don't pass go back to their defaults, even if they were swept. That is documented but easy to miss.
- **Suggested.** Raise in both cases. A flat list with a matrix of the same length stays valid.
- **Weigh.** Raising on a size change breaks scripts that rely on the documented fallback. A warning would not.

### Where a new ensemble starts

- **Today.** New parameters [keep the last state](known-issues.md#new-parameters-keep-the-last-state-and-reset-every-clock) unless you also pass variables.
- **Suggested.** Keep the default and add an explicit choice, such as `start="initial"` or `start="last"`.
- **Weigh.** An explorer usually continues. A database starts fresh for every batch. See [what applications need](plans/applications.md#what-applications-need-from-clode).

### Members that stop early

- **Today.** Silent unless you call `get_status()`.
- **Suggested.** One warning per solve with counts by reason. Reaching an event goal is not a warning.

### Default limits

- **Today.** `dtmax=0.5` and `max_steps=1,000,000`, [whatever the model's time unit](known-issues.md#step-limits-ignore-the-models-time-unit), and 1,000,000 samples per member for a trace.
- **Suggested.** Base `dtmax` on the time span. Give adaptive traces a memory budget.

### Event goals across calls

- **Today.** The goal compares with the running count, so [a goal passed during one call is never reached again](known-issues.md#an-event-goal-works-once).
- **Suggested.** Apply the goal per call when a run is split in pieces, with an explicit total for one call. Stop on `>=`.

### Observers after a transient

- **Today.** `transient()` leaves the observer alone, so a later `features()` [continues old samples](known-issues.md#transient-between-features-calls-leaves-stale-event-history).
- **Suggested.** For event detectors, raise an error unless the call sets `initialize_observer`. Leave `summary` alone.
- **Weigh.** Always resetting looks simpler, but `summary` averages the observed windows correctly across a gap, and a reset would silently drop the earlier ones.

### A helper for long runs

- **Today.** [Split the time span yourself](plans/long-runs.md#what-already-works). `initialize_observer` already chooses between totals so far and values for each piece.
- **To choose.** An option on each call, or a separate function? How much belongs in clODE, and how much in an application?
- **To choose.** Is a piece a length of time or a number of steps? Members that take small steps can make a time piece slow. Steps give [uneven physical progress](plans/long-runs.md#what-to-build) but don't force extra adaptive endpoints.

### One call for several outputs

- **Today.** Three calls, each a separate solve.
- **Options.** [A, B and C](plans/api.md#possible-calls). Write each for the real uses, then choose. The [kernel comparison](plans/unified-solver.md#first-prototype) can start first, because all three could use the same design.

### What a solve returns

- **Today.** A different type for each call. Status and time come from getters.
- **Suggested.** One result that owns its arrays, with the outputs, status and time reached. It should keep deferred buffers alive until they are fetched.

### Shape of a single-member result

- **Today.** `get_var_*` returns a 0-D value and `get_status()` returns shape `(1,)`. `get_timestamps()` drops axes of length one, so one member with three events and three members with one event both return `(3,)`.
- **Suggested.** Always keep the event axis. Nothing else tells those two apart. Whether a single member keeps its own axis is a preference.

### Settings for one method

- **Today.** Nowhere to put them. `SolverParams` is one fixed list.
- **Suggested.** A small settings object that belongs to the method. New [method families](plans/numerics.md#candidates) need it before they become public.

## Settled

Later work can rely on these. To change one, say what would break.

| Choice | What it protects |
| --- | --- |
| Remove the [old adapters](plans/api.md#adapters-to-remove) in one planned release, early on. Share the changes and a test branch with dependent projects first. | A simpler API |
| Until that release, existing calls and imports [keep working](architecture.md#compatibility). | Current scripts |
| Save traces only for chosen members. | Memory and speed at scale |
| Feature detection runs during the solve, on the device. | Measurements without storing full traces |
| Applications, including Gridtool, live in their own repositories. | A small core |
| A seed and member ID determine that member's noise. Ensemble size, batching, order and saved outputs don't. The [fix](known-issues.md#different-seeds-share-noise-paths) is still to come. | Noise replay, batching |
| Use established random number and sampling libraries instead of writing our own. | Statistical quality |

## Parked

Nothing needs an answer yet. Leave these alone until the last column happens.

| Question | Meanwhile | Take it up when |
| --- | --- | --- |
| Should members have IDs that survive filtering and batching? | A member is its position. [Seeding](plans/random-numbers.md#1-fix-seeding) uses that too. IDs can be added later without breaking a call. | [Batches](plans/long-runs.md#what-to-build) are being built |
| Should clODE describe named ranges with defaults and bounds? | Each application builds its own table. | The [example scripts](plans/applications.md#first-steps) end up using the same one |
| Where do Jacobians come from? | Not supported. The preferred route is a function from the user or an [existing differentiation package](plans/numerics.md#jacobians). | A linearly implicit method is being tried |
| What if a trace fills while measuring? | Can't happen, because each call has one kind of output. The suggestion is to keep measuring, mark the trace as cut short and leave `trajectory()` as it is. | The [prototype](plans/unified-solver.md#after-the-prototype) saves both from one loop |
| Should adaptive steps support an absolute tolerance alone? | [Unusable pairs](known-issues.md#adaptive-error-control-can-switch-off), including `reltol = 0`, should raise. Support can be added later without breaking a call. | Someone needs it |
| Finish the Lark XPP parser, improve the current reader or use another package? | The [current reader](../docs/xpp_files.md) and its [limits](known-issues.md#xpp-import-is-limited-and-can-change-an-equation) stay. | We know [which formats to support](plans/models.md#which-formats-and-frameworks) |

A parked *idea* stays in [ideas](ideas.md).
