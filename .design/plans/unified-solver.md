# One solver

**Goal.** Get final state, features, traces or both from the same steps, without slowing down the simplest solve. Status is on the [roadmap](../roadmap.md#one-solver). The public call is an [open decision](../decisions.md#one-call-for-several-outputs).

Traces with their events and thresholds marked are useful for diagnosing a run, teaching and inspecting a noisy result. **Save them only for chosen members.** At scale, even a small grid should not store every member's trace, and rarely every step.

A shared Python call, a shared loop and the number of device launches are separate choices. A normalized detector can still need a calibration pass.

## Ways to organize the kernels

We don't know the best design yet. Finding out is the first job, and it should also teach us what the outputs have in common.

| Design | How it works | To find out |
| --- | --- | --- |
| Shared helpers | Keep separate kernels. Move loading, stepping, stopping and saving into common functions. | How much repetition is left? |
| One source, specialized at build | One loop with optional parts. The compiler removes what a request doesn't use. | How many combinations do we build, and how long does each take? |
| One general kernel | Outputs are switched on and off at run time. | What do unused parts cost in registers and speed? |

An older design note described the optional parts well. A driver owns the solver state. Around it sit an optional warmup, a sampler for traces, an event detector and running reductions. It also warned against calling a trace an observer: a trace is defined by how often it saves, while an observer decides what happened. An observer that needs warmup or history still has to fit.

[Kernels and compilation](kernels.md) covers how these would be built, cached and measured.

## One object that owns several kernels

Who owns the context, buffers and programs is a separate question from how the loop is shared. Today `Simulator`, `FeatureSimulator` and `TrajectorySimulator` each own all three, so features and a trace of the same window need two simulators, two compiles and [two copies of the inputs that can drift apart](../known-issues.md#two-simulators-can-share-one-problem). One solver object could own the state buffers (initial state, parameters, random state, controller state) and build the transient, features and trajectory programs in one context.

- **Compile cost.** A feature program takes several times as long to build as a final-state program ([measured](kernels.md#what-we-have-measured)). Building every family up front would charge a plain solve for all of them, so build each one the first time it is used. Measure whether one combined source compiles faster than the sum.
- **Features and a trace of the same window.** There are three routes. *Continue*: the second call starts where the first ended, so the outputs cover different windows. *Replay*: a second pass from the saved start matches the first only if the start holds everything a call [continues from](../reference/continuation.md#what-continues), plus the random state with its spare normal and prepared increment and the observer state. That per-member snapshot is also what [continuation](../reference/continuation.md), [pieces and batches](long-runs.md) need, so define it once. *One loop*: the shared loop with optional storage, the last row of the prototype table below.
- **Control.** A call that names its outputs ([option B](api.md#possible-calls)) lets a planner choose one loop when one is built and replay launches otherwise, without changing the call. Replay also needs the [observer reset rule](../decisions.md#observers-after-a-transient), or it can continue from stale history.
- **Value.** Uncertain. The gain is mostly teaching, figures and diagnosing a noisy member. Weigh it against the added state that a solver object must keep consistent.

## What the loop must support

Agree on these before moving a kernel, because other streams build on them.

- A stop time for each member. Today all members share one duration. [Long runs](long-runs.md) need to finish some members while others continue.
- A step count that continues across launches. Today the save stride restarts with each call. Chunked traces and [counter-based noise](random-numbers.md#2-try-a-counter-based-generator) both need it.
- Rejected steps that leave measurements, samples and noise untouched.
- State a method or controller keeps between steps and calls.

## First prototype

Use it to compare the designs above. Build one loop that is compiled for each request, and keep it internal. Use fixed-step RK4, a directed threshold and one named trace channel. Include a crossing between samples and a member that never crosses.

| Request | Compare with |
| --- | --- |
| Final state and diagnostics | [`transient()`](../../clode/kernels/transient.cl), including the cost of the simplest path |
| Count and retain crossings | [`features()`](../../clode/kernels/features.cl), including counts after retained slots fill |
| Save one trace channel | [`trajectory()`](../../clode/kernels/trajectory.cl), including the initial sample, stride and valid length |
| Save crossings and the trace together | Both controls over the same steps. Recover the event time from the bracketing steps and check the state when the run stops. |

**Same results.** Check member order, attained time, stop reason, accepted steps and the next call.

**Acceptable cost.** Compare build time, execution, memory, writes, readback and register use where available. Choose the slowdown you would accept before measuring. If simple solves suffer, share just the accepted-step and stop logic.

The three kernels already make the same step call and use the same stop rules. Ignoring whitespace, [`trajectory.cl`](../../clode/kernels/trajectory.cl) adds 46 lines to [`transient.cl`](../../clode/kernels/transient.cl) and drops 7.

## After the prototype

1. Write down which design to use and why.
2. Move transient, trajectory and features onto the loop one at a time, behind the existing calls.
3. Extend to stochastic Euler, persistent and normalized observers, and adaptive retries.
4. Settle what happens when a trace fills while measuring, which is [parked](../decisions.md#parked) until then. Check an event at a save point.

## Selective threshold outputs

A database may need only counts and interval statistics. With 5 states and 10 auxiliaries, the normalized Schmitt detector returns 77 columns, or 109 when it saves one event. In single precision 65,536 rows of 109 columns take 29 MB, so memory alone is a weak reason to start. Look for a speedup first, and test the detector people use most.

Compare both [threshold detectors](../reference/observers.md#returned-fields) with full output. Try omitting each group separately.

- Event counts, times and retained coordinates
- Period, amplitude and maxima summaries
- State and auxiliary reductions and slope extrema

Keep internal counters and history even when a column is omitted. Check field names, order, shapes, build keys and persistent layout with zero, one and excess events, including across calls. Measure device storage and transfer savings before extending selection to other families.
