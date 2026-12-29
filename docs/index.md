<div id="clode-documentation"></div>

# clODE

Explore a dynamical system across many initial conditions or parameter values. clODE runs one independent solve per ensemble member on an OpenCL CPU or GPU. It can measure events and summarize the dynamics as it integrates.

<div id="quick-navigation"></div>

**[Install clODE](install.md) · [Run your first ensemble](getting_started.md) · [Browse examples](examples.md)**

<div id="core-concepts"></div>

## What do you need from each solve?

| I need… | Choose a simulator and check the result |
| --- | --- |
| A final state | Use [Simulator](api_reference.md#simulators) to advance past a transient. Check [time and status](continuation.md#solver-diagnostics-after-a-run). |
| Periods, peaks or crossings | Use [FeatureSimulator](feature_extraction.md). Check [which intervals contributed](observers.md#missing-measurements). |
| A time series or phase plane | Use [TrajectorySimulator](trajectory_simulation.md). Check [sampling and storage](trajectory_simulation.md#choosing-storage-and-checking-for-an-early-stop). |

## Bring your own model

Write an [ODE in Python or OpenCL C](specifying_odes.md), [load an XPP model](xpp_files.md) or [add stochastic terms](Ornstein-Uhlenbeck_process.md). Then [select your device](init_runtime.md), check [numerical accuracy](numerical_accuracy.md) and [measure performance](performance_notes.md).

These guides cover [the clODE 0.10 API](api_reference.md). Using an older installation? See the [0.9 guides](https://github.com/patrickfletcher/clODE/tree/dac4d033ce2495d82de7a23e1c694cf0d7886641/docs).
