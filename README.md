# clODE

[![PyPI version](https://img.shields.io/pypi/v/clode.svg)](https://pypi.org/project/clode/)
[![CI on main](https://github.com/patrickfletcher/clODE/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/patrickfletcher/clODE/actions/workflows/ci.yml?query=branch%3Amain)
[![Documentation](https://img.shields.io/badge/docs-online-blue.svg)](https://patrickfletcher.github.io/clODE/)
[![MIT License](https://img.shields.io/badge/license-MIT-blue.svg)](https://patrickfletcher.github.io/clODE/LICENSE/)

clODE is a Python package for large-scale simulation of ODE ensembles on OpenCL-capable CPUs and GPUs. It is built for parameter sweeps and ensemble studies where you need to run many related solves in parallel and extract features or summary statistics on the device, avoiding the memory and I/O cost of storing full trajectories. The package also includes numerically hardened single-precision timekeeping and summary accumulation paths for long ensemble workflows, with the tradeoffs documented in the numerical-accuracy guide.

clODE is particularly useful when you want to:

- sweep parameters across a dense grid and study ensemble behavior rather than individual trajectories
- compute periods, extrema, event counts, or event timestamps without storing all time samples
- leverage OpenCL for high throughput while keeping model authoring in Python

The package supports:

- models defined as typed Python RHS functions, OpenCL source files, or XPP files
- deterministic and stochastic ODE systems
- on-device feature and event extraction through stateful observers
- explicit OpenCL device inspection and single-device runtime selection from Python

## Installation

**Release candidate 0.10.0rc1** requires Python 3.11 or newer. The examples below use the 0.10 API. If you use 0.9.0 from PyPI, keep your existing environment and try the candidate in a separate one.

Install the dependencies from PyPI, then fetch only clODE from TestPyPI.

```bash
python -m pip install "numpy>=2.0.2" "pyopencl>=2025.2"
python -m pip install --index-url https://test.pypi.org/simple/ --no-deps --only-binary=:all: clode==0.10.0rc1
python -m pip check
```

You also need an OpenCL runtime for your CPU or GPU. See the [installation guide](https://patrickfletcher.github.io/clODE/install/) and [migration notes for 0.8 and 0.9 users](https://github.com/patrickfletcher/clODE/blob/main/CHANGELOG.md).

## Quick Start

Save this example as a Python file and run it so clODE can read the source of the right-hand side function. It computes the mean `x` for four Van der Pol oscillators with different damping parameters, without storing trajectories.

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
print(summary.get_var_mean("x"))
```

For a step-by-step walkthrough, richer event observers, and multiple workflow examples, see [Getting started](https://patrickfletcher.github.io/clODE/getting_started/) and [Feature extraction](https://patrickfletcher.github.io/clODE/feature_extraction/).

## Documentation

Start with [Installation](https://patrickfletcher.github.io/clODE/install/) to set up your OpenCL runtime, then [Getting started](https://patrickfletcher.github.io/clODE/getting_started/) for your first end-to-end example.

Workflow guides:

- [Feature extraction](https://patrickfletcher.github.io/clODE/feature_extraction/) — compute periods, extrema, and event data without storing trajectories
- [Trajectory simulation](https://patrickfletcher.github.io/clODE/trajectory_simulation/) — store time samples for plotting and inspection
- [Continuation and repeated runs](https://patrickfletcher.github.io/clODE/continuation/) — default continued solves, explicit resets, and split-window behavior
- [Specifying ODE systems](https://patrickfletcher.github.io/clODE/specifying_odes/) — Python, OpenCL, and XPP model definition
- [Stochastic simulation](https://patrickfletcher.github.io/clODE/Ornstein-Uhlenbeck_process/) — add Wiener-process terms

Reference and examples:

- [API reference](https://patrickfletcher.github.io/clODE/api_reference/)
- [Examples](https://patrickfletcher.github.io/clODE/examples/)
- [Numerical accuracy](https://patrickfletcher.github.io/clODE/numerical_accuracy/)
- [Performance notes](https://patrickfletcher.github.io/clODE/performance_notes/)
- [Full docs](https://patrickfletcher.github.io/clODE/)

## Repository Layout

- `clode/` — maintained Python package source.
- `docs/` — MkDocs documentation.
- `examples/` — runnable workflow examples.
- `test/` — regression suite, including `core_numerics/` for the release gate.
- `paper/` — software paper source.

## Contributing

See [CONTRIBUTING.md](https://github.com/patrickfletcher/clODE/blob/main/CONTRIBUTING.md) for local setup, test bundles, docs commands, and contributor expectations. The package uses a release gate over `test/core_numerics/`, an extended test suite, and automated CI for reproducibility.

## License

clODE is distributed under the MIT License. See [LICENSE](https://patrickfletcher.github.io/clODE/LICENSE/).
