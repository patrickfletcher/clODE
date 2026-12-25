# Finishing an ensemble run across launches

**Design proposal.** The [existing continuation contract](continuation_timebase_note.md) gives every member a new window. Keep that behavior available. A researcher may instead want to submit one experiment, collect results in pieces and leave each finished member where it stopped.

## Three independent choices

| Question | Proposed rule | Failure to guard against |
| --- | --- | --- |
| When is a member finished? | Specify an absolute deadline, a cumulative event count or the first of both. Bound work for members that never produce an event. | A member advances again after meeting its goal, or a quiet member runs forever. |
| When should execution return control? | Pause pending members after bounded time, work or a page of output. Resume from each attained endpoint. | A pause resets measurement history, duplicates an event or shifts the sampling schedule. |
| How many members fit? | If allocations require it, submit subsets of the original ensemble and restore results by [member identity](pyopencl_leverage_audit.md#member-indexing-and-device-layout). | The device schedules work-groups, but a launch still needs [buffers](../../clode/_opencl/buffers.py) for all submitted members. |

## Decisions before an implementation

- Distinguish hard limits from opt-in pauses. Decide how to treat fixed-step overshoot, simultaneous time and event completion, and full storage. Keep event goals independent of retained slots. Report partial output explicitly.
- Preserve the accepted state, physical time, step proposal, random stream and observer history. Carry the sampling phase across pages. A transient, a warmup, a deliberate parameter switch and a storage pause have different scientific meanings.
- Freeze finished and failed members. Preserve each final time, count and reason. Bound retries, detect lack of progress and specify what cancellation returns. A possible first design uses a host loop and device-side active flags. Measure its cost before choosing a public interface.

## Comparisons that can disprove the design

1. Compare a single aligned fixed-step solve with unequal chunks. Include an early event, one at a join, a quiet member and a failure. Check counts, event times, endpoint states and reasons.
2. Save every third accepted step. Splitting at step four should preserve global samples 0, 3, 6 over eight steps. Ordinary trajectory calls save 0, 3 and then 4, 7. Dropping a duplicate alone cannot restore the cadence.
3. Test adaptive error against a reference. A shorter window can change the accepted mesh. For a seeded stochastic comparison, specify the mapping of streams to members and the step schedule.
4. Repeat with an uneven final batch and a rectangular input. Compare per-member results, memory, readback, rebuilds and time to a valid measurement.
