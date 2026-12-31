<div id="understanding-device-state-and-outputs"></div>

# Trajectory Simulation

`TrajectorySimulator` stores sampled trajectories for plotting, post-processing, and inspection.

A single member returns one `TrajectoryOutput`. An ensemble returns a list in [member order](continuation.md#match-diagnostics-to-a-parameter-grid). Each trace contains times (`t`), states (`x`), derivatives (`dx`) and, if the model declares auxiliary variables, their values (`aux`) for that call.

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

If storage fills and `update_x0=True` (the default), the next call starts at the last retained sample and requests a **new full window**. The next trace repeats that sample. If you need to retry the original interval from its initial conditions, plan ahead with `update_x0=False` and account for the [controller and random number state](continuation.md#what-continues-automatically).

<div id="python"></div>

## Example - FitzHugh-Nagumo oscillator

The following example simulates the FitzHugh-Nagumo oscillator with the fixed-step RK4 stepper.

```py run source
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
    max_store=10_002,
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

<div id="continuation-and-split-windows"></div>

## Join successive trajectory windows

A second `trajectory()` call advances every member again. [Joining windows](continuation.md#trajectory-windows) requires checking the boundary and sampling interval for each trace. See the [runnable comparison](https://github.com/patrickfletcher/clODE/blob/main/examples/continuation.py).

## Solver diagnostics

Use [solver diagnostics](continuation.md#solver-diagnostics-after-a-run) for the reason each member stopped, accepted steps and the last step width. A trace can have fewer samples than steps.
