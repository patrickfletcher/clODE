# clODE

[![PyPI version](https://img.shields.io/pypi/v/clode.svg)](https://pypi.org/project/clode/)
[![CI on main](https://github.com/patrickfletcher/clODE/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/patrickfletcher/clODE/actions/workflows/ci.yml?query=branch%3Amain)
[![Documentation](https://img.shields.io/badge/docs-online-blue.svg)](https://patrickfletcher.github.io/clODE/)
[![MIT License](https://img.shields.io/badge/license-MIT-blue.svg)](https://patrickfletcher.github.io/clODE/LICENSE/)

clODE solves ensembles of ordinary differential equations on OpenCL CPUs and GPUs. Sweep parameters or initial conditions from Python and measure the dynamics on the device. For example, you can map oscillation periods without storing every trajectory, then simulate selected cases for inspection.

Define a model in typed Python, OpenCL C or a [supported subset of XPP](https://patrickfletcher.github.io/clODE/xpp_files/). Choose a final state, sampled trajectories or on-device summaries and events. Each simulator uses one device.

## Installation

For clODE 0.10, use Python 3.11 or later and an [OpenCL runtime](https://patrickfletcher.github.io/clODE/install/#choose-an-opencl-runtime) for your device. In a virtual environment, run

```bash
python -m pip install "clode~=0.10.0"
python -m pip check
```

Upgrading from 0.8 or 0.9? Read the [migration notes](https://github.com/patrickfletcher/clODE/blob/main/CHANGELOG.md#migrating-from-08-or-09) first.

## Quick Start

Save this as a Python file so clODE can read the source of the model function. The default observer computes the time mean of `x` for four Van der Pol oscillators without saving trajectories.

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


simulator = clode.FeatureSimulator(
    rhs_equation=van_der_pol,
    variables={"x": 1.0, "y": 1.0},
    parameters={"mu": 0.1},
    t_span=(0.0, 200.0),
)

simulator.set_ensemble(parameters={"mu": np.array([0.01, 0.5, 2.0, 4.0])})
summary = simulator.features()
print(simulator.get_status())
print(summary.get_var_mean("x"))
```

Check that each status is `clode.SolverStatus.COMPLETED` before comparing the means. All four values include the initial transient.

## Explore further

- [Run your first ensemble](https://patrickfletcher.github.io/clODE/getting_started/) and [define a model](https://patrickfletcher.github.io/clODE/specifying_odes/).
- [Measure events](https://patrickfletcher.github.io/clODE/feature_extraction/), [inspect trajectories](https://patrickfletcher.github.io/clODE/trajectory_simulation/) or [simulate stochastic systems](https://patrickfletcher.github.io/clODE/Ornstein-Uhlenbeck_process/).
- Check [repeated solves and diagnostics](https://patrickfletcher.github.io/clODE/continuation/) and [numerical accuracy](https://patrickfletcher.github.io/clODE/numerical_accuracy/).
- Browse [examples](https://patrickfletcher.github.io/clODE/examples/) and the [API reference](https://patrickfletcher.github.io/clODE/api_reference/).

See [Contributing](https://github.com/patrickfletcher/clODE/blob/main/CONTRIBUTING.md) for development and testing. clODE is distributed under the [MIT License](https://patrickfletcher.github.io/clODE/LICENSE/).
