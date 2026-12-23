# Trajectory Simulation

`TrajectorySimulator` stores sampled trajectories for plotting, post-processing, and inspection.

## Understanding Device State and Outputs

When you call `trajectory()`, clODE returns only the trajectory samples generated during that call. Each call produces a new `TrajectoryOutput` object for that window only; it does not concatenate past windows for you.

With the default `update_x0=True`, repeated `trajectory()` calls continue both state and time into the next nominal window automatically. Pass `update_x0=False` when you want to inspect a window without applying that default continuation handoff afterward.

## Choosing storage and checking for an early stop

`max_store` counts samples **per ensemble member, including the initial point**. The solver then stores one sample every `nout` accepted steps. Both settings must be positive. Once the last slot fills, that member stops at the sample it just stored. With `max_store=1` only the initial point fits.

Members can save different numbers of samples. Use `len(trace.t)` for each returned trace. clODE excludes unused slots before converting samples to NumPy float64, including when you defer retrieval with `fetch_results=False`.

For example, with `dt=0.25`, `nout=2` and a requested interval of 0 to 1, two slots hold times 0 and 0.5. The solve stops early at 0.5. Three slots also hold time 1 and the solve completes.

```python
traces = simulator.trajectory()
status = simulator.get_status()
limited = status == clode.SolverStatus.OUTPUT_CAPACITY_REACHED
if limited.any():
    print("Storage filled at", simulator.get_final_time()[limited])
```

An exact fit at the requested end reports `COMPLETED`. If the step budget and storage run out together before the end, `MAX_STEPS_REACHED` takes precedence. Check the status even if you defer fetching the traces.

For a run of up to `N` accepted steps, `1 + ceil(N / nout)` slots let the solver reach the end without an earlier capacity stop. A final step between storage points is not automatically sampled. Use `get_final_time()` and `get_final_state()` for the attained endpoint.

After a capacity stop with default continuation, the next call starts at the last retained sample and requests a **new full window**. Drop the duplicate boundary sample when joining traces. If you need to retry the original interval from its initial conditions, plan ahead with `update_x0=False` and account for the [controller and random number state](continuation.md#what-continues-automatically).

## Example - FitzHugh-Nagumo oscillator

The following example simulates the FitzHugh-Nagumo oscillator with the fixed-step RK4 stepper.

### Python

```py run
import clode
import matplotlib.pyplot as plt
import numpy as np
from typing import List

def fitzhugh_nagumo(
    time: float,
    variables: List[float],
    parameters: List[float],
    derivatives: list[float],
    aux: list[float],
    wiener: list[float],
) -> None:
    V: float = variables[0]
    w: float = variables[1]

    a: float = parameters[0]
    b: float = parameters[1]
    current: float = parameters[2]
    epsilon: float = parameters[3]

    dV: float = V - V ** 3 / 3 - w + current
    dw: float = epsilon * (V + a - b * w)

    derivatives[0] = dV
    derivatives[1] = dw

a = 0.7
variables = {"V": 1.0, "w": 0.0}
parameters = {"a": a, "b": 0.8, "current": 0.0, "epsilon": 1.0 / 12.5}

simulator = clode.TrajectorySimulator(
    rhs_equation=fitzhugh_nagumo,
    variables=variables,
    parameters=parameters,
    stepper=clode.Stepper.rk4,
    t_span=(0, 200),
    dt=0.02,
)

ensemble_parameters = {"current": np.arange(0.0, 0.6, 0.1)}

simulator.set_ensemble(parameters=ensemble_parameters)

trajectories = simulator.trajectory()

plt.figure(figsize=(8, 6))
for index in range(len(trajectories)):
    label = f"I={ensemble_parameters['current'][index]:.1f}"
    plt.plot(trajectories[index].x["V"], trajectories[index].x["w"], label=label)
plt.xlabel("V")
plt.ylabel("w")
plt.legend()
plt.title("FitzHugh-Nagumo phase plane")
plt.show()

# Plot the time series
plt.figure(figsize=(8, 6))
for index in range(0, len(trajectories), 2):
    label = f"I={ensemble_parameters['current'][index]}"
    plt.plot(trajectories[index].t, trajectories[index].x["V"], label=label)
plt.xlabel("t")
plt.ylabel("V")
plt.legend()
plt.title("FitzHugh-Nagumo time series")
plt.show()
```

## Continuation and Split Windows

By default, repeated `trajectory()` calls already march forward window by window: after each solve, clODE promotes `xf -> x0`, continues the hidden timebase from the attained per-item final times, and shifts the nominal requested window by one duration.

To reproduce one long run using multiple windows:

1. Run `trajectory()` once with your first time window.
2. Run `trajectory()` again for each additional window.
3. Concatenate the returned windows on the host and drop the duplicate boundary sample from later windows if needed.

Use `set_tspan((start, end))` only when you intentionally want to reset or branch to a new shared absolute start time. `get_tspan()` reports the nominal requested window; `get_final_time()` reports the attained absolute final time for each ensemble member.

For a complete runnable example and detailed continuation semantics, see [continuation.md](continuation.md) and [examples/continuation.py](https://github.com/patrickfletcher/clODE/blob/main/examples/continuation.py).

## Solver diagnostics

After `trajectory()`, inspect solver diagnostics on the simulator instead of inferring them from the returned samples:

- `get_status()` reports completion, the step limit, exhausted trajectory storage, a time step or window too small to advance time (`NO_PROGRESS`), or an [adaptive trial that failed at the minimum step](continuation.md#adaptive-step-limits) (`STEPPER_FAILED`).
- `get_step_count()` reports accepted step counts
- `get_last_accepted_dt()` reports the width of the last accepted step
- `get_dt()` reports the continuation step size stored on the device. For adaptive steppers this is the controller's proposal before the [next window limits the trial](continuation.md#adaptive-step-limits).

This is especially useful when `TrajectorySimulator` stops early because of `max_store` or `nout`-driven storage policy rather than because the requested end time was reached.
