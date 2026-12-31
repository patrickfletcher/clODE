<div id="basic-concepts"></div>

# Getting Started

These examples use the **clODE 0.10 API**. Check the [installation guide](install.md) before running them. For clODE 0.9.0, use the [0.9 getting started guide](https://github.com/patrickfletcher/clODE/blob/dac4d033ce2495d82de7a23e1c694cf0d7886641/docs/getting_started.md).

<div id="example-van-der-pol-summaries-without-stored-trajectories"></div>

## Compare four Van der Pol oscillators

How large does `x` get for each of four damping parameters? The Van der Pol oscillator has two state variables and one parameter.

$$
\dot{x} = y, \qquad \dot{y} = \mu (1 - x^2) y - x
$$

Save the following block as a Python file and run it. clODE reads the source of the typed model function. The order of the keys in `variables` and `parameters` matches the indices in the function.

```python
from typing import List

import clode
import numpy as np


def van_der_pol(
    t: float,
    variables: List[float],
    parameters: List[float],
    derivatives: List[float],
    aux: List[float],
    wiener: List[float],
) -> None:
    x: float = variables[0]
    y: float = variables[1]
    mu: float = parameters[0]

    derivatives[0] = y
    derivatives[1] = mu * (1.0 - x * x) * y - x


t_span = (0.0, 200.0)
mu_values = np.array([0.01, 0.5, 2.0, 4.0])

integrator = clode.FeatureSimulator(
    rhs_equation=van_der_pol,
    variables={"x": 1.0, "y": 1.0},
    parameters={"mu": 0.1},
    t_span=t_span,
)

integrator.set_ensemble(parameters={"mu": mu_values})
summary_output = integrator.features()
print(integrator.runtime_description)
print(integrator.get_status())
print(integrator.get_final_time())
print(summary_output.get_var_max("x"))
```

Expect four results in `mu_values` order. Check that each status equals `clode.SolverStatus.COMPLETED` and inspect the times reached. A successful solve can still need a [smaller step](numerical_accuracy.md). The summary includes the initial transient and reports the largest sampled value of `x`.

For an oscillation period, choose an [event observer](feature_extraction.md#which-observer-should-i-use). If you need only the final state, use `clode.Simulator` with `transient()` and `get_final_state()`.

## Ensemble inputs and layout

Each **ensemble member** is one simulation with its own inputs. Here one simulator runs four members, one for each value of `mu`.

Use `set_ensemble` with named initial values or parameters. Scalars apply to every member. Arrays within a mapping share a shape. For a parameter grid, the last axis varies fastest. Matching named grids let you use the same indices for [inputs, summaries and diagnostics](continuation.md#match-diagnostics-to-a-parameter-grid).

You can also supply a matrix with one member per row and one column per variable or parameter in declaration order. Use `set_repeat_ensemble(n)` for [repeated stochastic realizations](Ornstein-Uhlenbeck_process.md).

## Trajectories

To inspect the same **initial window**, append this block to your file. It creates a separate simulation from the original inputs. Plotting requires Matplotlib.

```python
import matplotlib.pyplot as plt

tracer = clode.TrajectorySimulator(
    rhs_equation=van_der_pol,
    variables={"x": 1.0, "y": 1.0},
    parameters={"mu": 0.1},
    t_span=t_span,
    max_store=50_000,
)
tracer.set_ensemble(parameters={"mu": mu_values})
traces = tracer.trajectory()
print(tracer.get_status())
for mu, trace in zip(mu_values, traces):
    plt.plot(trace.t, trace.x["x"], label=f"mu = {mu}")
plt.xlabel("Time")
plt.ylabel("x")
plt.legend()
plt.show()
```

[Check storage limits](trajectory_simulation.md) before interpreting the end of a trace. Another `trajectory()` call on this simulator [continues from each attained state and time](continuation.md) by default.
