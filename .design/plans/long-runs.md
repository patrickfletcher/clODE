# Long and large runs

**Goal.** Stay in control of a long run. See how far it has got, stop it when you have seen enough and keep the work already done. Status is on the [roadmap](../roadmap.md#long-and-large-runs).

Today each call runs one integration launch, plus an initialization launch when an observer needs one. The device is busy and Python waits until every member finishes. You choose a time span and hope it is long enough and not too long.

## What already works

`features()` keeps its measurement between calls, so a long measurement can be split with today's API.

```python
simulator.transient()
simulator.initialize_observer()
simulator.set_tspan((0.0, total / pieces))
for piece in range(pieces):
    simulator.features(initialize_observer=False, fetch_results=False)
    # Report progress, fetch results so far or stop here.
```

With the burst model on one GPU (0.10.0), a 128 × 128 plane gave the same feature table in 50 pieces as in one call with fixed steps, in the same total time. The longest wait fell from 0.5 s to 0.01 s. With adaptive steps a few percent of members changed a count, about as many as a slight change in tolerance.

**It breaks with an event goal.** Members that reached the goal start again on the next piece, and the [goal is ignored on a continued call](../known-issues.md#an-event-goal-works-once). The kernels need a way to leave finished members alone.

## Decimal windows

Fixed steps need windows that are whole multiples of `dt`. Each window's length is the difference of two rounded endpoints, so a nominal 0.1 window can take one step or two, and ten such calls [overshoot the end](../known-issues.md#splitting-a-fixed-step-run-at-decimal-times-overshoots). A helper should hold a global target time and step count, and split the span by step count, rather than repeat ordinary calls. Test it on the case in that entry.

## What to build

| Step | What it gives | Needs |
| --- | --- | --- |
| 1. A helper around the loop above | Progress, cancel and results so far, for runs without an event goal | Nothing |
| 2. A stop time and a finished flag for each member | The same for runs with an event goal | The [shared loop](unified-solver.md#what-the-loop-must-support) |
| 3. Batches | More members than fit in memory | The [seeding fix](random-numbers.md#1-fix-seeding) |
| 4. Trace pages | Long traces without one huge buffer | A sample count that continues across calls |
| 5. Overlapping copies | Less idle time when saving traces | Trace pages and measurements. The [copy was a small part](../known-issues.md#results-pass-through-python-lists) of a feature run. |

Batches and pieces should combine. Keep the loop in Python, where progress and cancel are easy to follow. Splitting by global member ID, scattering results back by ID and keeping each member's noise identity let batches match one solve. Pieces need a finished mask for each member and saved step, controller, noise, history and stride state. Compare split runs with continuous ones, not only latency. Pieces measured in steps give variable physical progress but avoid forcing extra adaptive endpoints. Settle what a partial result means before streaming goes into the shared loop.

## Define finished

- Use an end time, an event goal with a time limit, or both.
- Leave finished and failed members alone. Separate a pause from a hard limit.
- Decide what happens on overshoot, when an event and the end time coincide, after cancel and when a member makes no progress.

## Open questions

- Should features between pieces be totals so far, values for each piece, or both?
- Should a piece be a length of time or a number of steps? Members that take small steps can make a time piece slow.
- What should the helper look like: an option on each call, or a separate function?
- How much belongs in clODE, and how much in an application?

## Compare with one plain run

- Compare a fixed-step run with uneven pieces. Include an event at a join, a quiet member and a failure.
- Keep state, time, step proposal, noise path, observer history and sampling phase. With `nout=3`, eight steps split after step four should still save steps 0, 3 and 6. [Ordinary calls](../../docs/continuation.md#trajectory-windows) restart the stride.
- For adaptive runs, compare the change from splitting with the change from a slightly different tolerance.
- Repeat on a rectangular grid with an uneven last batch. Check that no piece or batch causes a rebuild.
- For batches and transfers, check [valid output ranges](../reference/opencl.md#output-validity-and-readback), buffer lifetimes and [actual allocations](../../clode/_opencl/buffers.py).
