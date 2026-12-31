# Run an XPP model

Pass a `.xpp` file as `src_file` to `Simulator`, `TrajectorySimulator`, or `FeatureSimulator`. clODE writes a `.cl` file with the same stem beside the model, replacing any existing file of that name. Use a writable directory and keep hand-written OpenCL sources under a different name.

For example, save this as `decay.xpp`:

```text
init x=1
par rate=0.5
aux square=x^2
x'=-rate*x
```

Supply state and parameter values in the order of the `init` and `par` declarations. The Python values set the actual initial state and parameters. Specify integration settings in Python, not in XPP `@` directives.

```python
import clode

simulator = clode.TrajectorySimulator(
    src_file="decay.xpp",
    variables={"x": 1.0},
    parameters={"rate": 0.5},
    t_span=(0.0, 1.0),
    dt=0.125,
)
trajectory = simulator.trajectory()
print(trajectory.x["x"][-1], trajectory.aux["square"][-1])
```

At time 1 the two values should be close to `0.60653` and `0.36788`. When loading `.xpp` directly, clODE infers auxiliary names in declaration order. If you pass `aux` explicitly, it must match that list exactly. For this model `aux=["square"]` is valid; `aux=[]` raises `ValueError`.

## Inspect or convert the model separately

```python
from pathlib import Path

import clode

definitions = clode.read_ode_parameters(Path("decay.xpp").read_text())
parameters, auxiliaries, initial_values, dx, noise, statements = definitions
source = clode.format_opencl_rhs(*definitions)
filename = clode.convert_xpp_file("decay.xpp")
```

`format_opencl_rhs` returns source text. `convert_xpp_file` writes `decay.cl` and returns its filename. If you pass that `.cl` file directly to a simulator, supply `aux=list(auxiliaries)` yourself. clODE cannot infer the names from raw OpenCL.

## Limitations

The converter handles a subset of XPP syntax, does not preserve formatting, and supports only some exponent expressions. Inspect the generated equations and check the results against a known solution before using a new model.

Known cases that compute something other than what the XPP text says:

- `1/2` is integer division and gives 0. Write `1.0/2.0`.
- Decimal literals become single-precision constants, even when the simulator runs in double precision.
- Exponents are matched by text, so a multi-digit exponent can combine with another name. With parameters `k` and `k0`, `k^20` became `k*k0`. Use single-digit exponents.
- `y/k^2` becomes `y/k*k`. Write `y/(k^2)`.
- A literal such as `1.0e-5` fails to build.

Print `clode.format_opencl_rhs(*definitions)` as shown above to inspect the result.
