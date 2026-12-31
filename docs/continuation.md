<div id="continuation-and-repeated-runs"></div>

# Continue integrating from the last state

Call `transient()`, `trajectory()` or `features()` again to advance in time. With the default `update_x0=True`, each member starts the next solve from the state and time it reached. **Each member gets another full requested duration**, even if it stopped early.

## What continues automatically

Repeated calls also keep the adaptive solver's proposed next step size and the state of the random number generator. A second `features()` call normally extends the same [observation](#feature-windows-and-observer-state).

Passing `update_x0=False` skips the state and time handoff. The controller, random stream and observer can still advance. Use a fresh simulator and the same inputs and seed for a replay.

## Requested window versus attained time

- `get_tspan()` returns the requested window for the next solve.
- `get_final_time()` returns the time each member reached in the last solve.

Suppose the first window is [0, 10]. One member stops at time 6 and another reaches 10. The next nominal window is [10, 20]. Without further stops or overshoot, a second call takes those members to **16 and 20**. To compare all members at time 10, inspect their status and attained times before continuing.

`set_ensemble(...)` resubmits problem data and resets the clocks to the nominal start. If you change a parameter at time 10, make sure each participating member has reached the switch time under the previous conditions. Otherwise you can skip part of a forced experiment.

## Adaptive step limits

BS23 and Dormand–Prince limit each trial to the remaining duration of the current window and to `dtmax`. This includes the first step of each window and retries after an error estimate is too large. For example, with `t_span=(0, 0.0625)` and `dt=0.25`, the largest first trial is 0.0625. If the error check passes, the solve finishes in one step. Fixed-step methods keep their configured width and can overshoot.

The controller normally uses a minimum step of 16 spacings between representable times in the forward direction. This applies on either side of zero. A smaller `dtmax` or final interval takes precedence. If a trial at or below that minimum fails the error check, the member reports `STEPPER_FAILED`. If the step cannot advance the absolute time in the selected precision, it reports `NO_PROGRESS`. Neither case accepts the trial state.

BS23 and Dormand–Prince also reject a trial if any candidate state component, endpoint derivative or error estimate is infinite or `NaN`. They retry with a smaller step when possible. If the solve stops, the final state, step count and last accepted width exclude rejected trials. This check does not cover auxiliary values or fixed-step methods. Check the quantities you use for finiteness and [verify accuracy by refining the step](numerical_accuracy.md#checking-adaptive-results).

## The explicit controls

- `set_tspan((start, end))` sets the requested window and resets every member's clock to `start`. Passing `t_span=` to a solve does the same.
- `shift_x0()` makes each member's final state its next initial state without changing the time.
- `shift_tspan()` advances the requested window by one duration and starts each member at the time it reached.

Both shift methods require a current solve result, even if you defer fetching it. They raise `ValueError` before the first solve or after an input reset invalidates the result. An early stop still produces a result. Check `get_status()` before deciding whether to continue.

## Common workflows

### Keep solving forward in equal windows

For the common case, just call the same solve method again:

```python
simulator.features()
simulator.features()
simulator.features()
```

With the default `update_x0=True`, each call continues the previous one.

With fixed steps, use window lengths that are whole multiples of `dt` that binary arithmetic represents exactly, such as `dt=0.125`. Each window length is the difference of two rounded endpoints, so a nominal 0.1 window with `dt=0.1` can take two steps instead of one. Ten such RK4 calls from `[0, 0.1]` ended at about 1.4 in single precision and 1.3 in double precision. Adaptive steppers clip the last step to the window and end at the right time, but a window that rounds to zero length reports `NO_PROGRESS`, so check `get_status()` for each window.

<div id="reset-or-branch-to-a-new-shared-start-time"></div>

### Set a shared start time

Use `set_tspan()` when you want the next solve to use a specific shared absolute start time:

```python
simulator.set_tspan((200.0, 250.0))
simulator.features(update_x0=False)
```

This keeps the current initial state, including a final state already promoted on the device. If you used `update_x0=False` and want that solve's final state at a new start time, call `shift_x0()` **before** `set_tspan()`. Use a fresh simulator or new initial conditions for a full state reset.

### Manage the handoff explicitly

If you need host-side logic between solves, disable the automatic handoff and apply the pieces yourself:

```python
simulator.transient(update_x0=False)
simulator.shift_x0()
simulator.shift_tspan()
```

Apply only one of those helpers when that is the behavior you want.

## Trajectory windows

Each [trajectory](trajectory_simulation.md) starts with the current initial sample. Join each member's windows separately. Drop the first sample of the next window only if the previous trace already includes that boundary. A final step between scheduled outputs can leave the old trace short of its endpoint.

Every call restarts the `nout` counter. With `nout=3`, eight fixed steps save steps 0, 3 and 6. Two calls of four steps each save 0, 3 and then 4, 7. Align splits to the sampling stride if you need the same samples. Adaptive methods may also take different steps near a window boundary.

## Feature windows and observer state

Each `features()` call normally extends the observation. Use `initialize_observer=True` to begin a new observation on the current state. Normalized detectors then repeat their calibration pass (warmup).

An event stop applies to the call in which it occurs. A later call can advance that member again, and the event goal isn't applied again to a member whose count has already reached it. Set `max_event_count=0` when you split a run into calls. Check [counts and measurement validity](observers.md#missing-measurements) before extending the window.

For a stochastic model, `Simulator` and `FeatureSimulator` discard the prepared noise draw and the adaptive step proposal when you change solver settings between windows. This includes `set_solver_parameters()` with no arguments, a change of `nout` and a change of only `max_steps`. A seeded second window then differs from an uninterrupted run. Set every solver setting before the first window, then call `seed_rng()`. `TrajectorySimulator` keeps both through storage-only changes.

## Solver diagnostics after a run

- `get_status()` returns the stop reason for each member (see below)
- `get_final_time()` returns the attained time
- `get_step_count()` returns accepted step counts
- `get_last_accepted_dt()` returns the width of the last accepted step
- `get_dt()` returns the fixed step size or the adaptive solver's proposed next step size

| `clode.SolverStatus` | What happened |
| --- | --- |
| `COMPLETED` | Reached or passed the requested duration. This takes precedence over an event on the last step. |
| `TERMINAL_EVENT_REACHED` | The observer reached its event count before the window ended. |
| `MAX_STEPS_REACHED` | The step budget ran out. |
| `OUTPUT_CAPACITY_REACHED` | Trajectory storage filled before the end. |
| `NO_PROGRESS` | The window or a step could not advance time in the chosen precision. |
| `STEPPER_FAILED` | The stepper could not accept a trial. See [adaptive step limits](#adaptive-step-limits). |

For adaptive steppers, `get_dt()` preserves the controller's proposal even when the current window has ended. It can exceed the last accepted width or the duration of the next window. The next solve applies its own time limit before evaluating the first trial.

### Match diagnostics to a parameter grid

When you pass a grid to `set_ensemble(parameters={"rate": rates})`, all five diagnostics use the same grid indices as `rates`. For a grid of shape `(2, 3)`, `get_status()[1, 0]` and `get_final_time()[1, 0]` describe the solve for `rates[1, 0]`. The same rule applies to grids of initial values.

Final states have one row per member and trajectories have one list entry per member for a multi-member ensemble. The last grid axis varies fastest (NumPy C order), so cell `[1, 0]` in this example is member 3. Use `get_status().ravel()` to match those rows, or `get_final_state()[:, 0].reshape(rates.shape)` to plot the first state variable on the grid.

## Single-precision note

clODE keeps solver time in compensated solve-relative form and lets observers consume that solver-owned elapsed time instead of rebuilding large float32 time differences on every step. That materially improves endpoint accuracy, periods, durations, and time-weighted summaries in long single-precision runs, especially when the solve window starts at a large absolute time.

It does not change float32 spacing itself. Absolute timestamps can still quantize in `ulp(t)`-sized jumps, and double precision or shorter windows remain the safer choice when fine absolute-time fidelity is the requirement.

For the detailed demonstrations and tradeoffs, see [numerical_accuracy.md](numerical_accuracy.md).

## Runnable example

The script `examples/continuation.py` compares one long run with two successive solves for both `TrajectorySimulator` and `FeatureSimulator`.
