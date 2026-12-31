<div id="specifying-odes"></div>

# Define an ODE model

Use a typed Python function (`rhs_equation=`), an OpenCL C file (`src_file=`) or [an XPP file](xpp_files.md). Supply variables and parameters in the same order as the model reads them. Write a derivative for every state variable.

## OpenCL

Define `getRHS` in your source file. When loading raw OpenCL, pass auxiliary names in the order in which the function writes them.

``` c
void getRHS(const realtype t,
            const realtype variables[],
            const realtype parameters[],
            realtype derivatives[],
            realtype aux[],
            const realtype wiener[]);
```

## Python

Save your model in a Python file so the converter can read its source. Annotate the arguments, return type and local variables as in [Getting Started](getting_started.md). The solver passes time, state, parameters, derivatives, auxiliary values and noise in that order.

You can also call a Python-defined `InitialValueProblem` from SciPy. This example requires SciPy in your environment.

```python
from scipy.integrate import solve_ivp

import clode


def getRHS(
    t: float,
    variables: list[float],
    parameters: list[float],
    derivatives: list[float],
    aux: list[float],
    wiener: list[float],
) -> None:
    rate: float = parameters[0]
    offset: float = parameters[1]
    derivatives[0] = rate * variables[0] + offset


ivp = clode.InitialValueProblem(
    variables={"x": 0.0},
    parameters={"rate": -0.5, "offset": 1.0},
    rhs_equation=getRHS,
)

solution = solve_ivp(ivp, (0.0, 10.0), [0.0])
solution_with_args = solve_ivp(ivp, (0.0, 10.0), [0.0], args=(-0.25, 0.5))
```

When `solve_ivp(..., args=(...))` is used, the positional values are mapped onto
the IVP's declared parameter order.

## Arithmetic operations

Use `+`, `-`, `*`, `/` and `**` in expressions. Use `fmod(x, y)` for a floating-point remainder. The converter emits OpenCL `%` for Python `%`, which requires integer operands.

Division follows C rules, not Python's. `1 / 2` is integer division and gives 0 on the device, and a local declared `a: float = 3` becomes an integer `int a = 3`, so `a / 2` is 1. Write decimal operands and initializers (`1.0 / 2.0`, `a: float = 3.0`) and read the generated source before trusting a new model.

```py run source
from clode import OpenCLConverter, fmod

def get_rhs(t: float,
            variables: list[float],
            parameters: list[float],
            derivatives: list[float],
            aux: list[float],
            wiener: list[float]) -> None:
    x: float = variables[0]
    y: float = variables[1]

    derivatives[0] = x + y
    derivatives[1] = x - y
    aux[0] = x * y
    aux[1] = x / y
    aux[2] = x ** 3
    aux[3] = fmod(x, y)

converter = OpenCLConverter()
print(converter.convert_to_opencl(get_rhs))
```

The converter simplifies integer literal exponents from 0 through 4. Other integer exponents use `pown`. Floating-point exponents use `pow`. Inspect the generated source when the base can be negative.

## Using builtins (sin, exp, etc.)

Use supported function names directly in the model. For example, import `exp` from `clode`. The following tables list common functions.

| Sine   | Cosine | Tangent | Other    |
|--------|--------|---------|----------|
| sin    | cos    | tan     | atan2    |
| asin   | acos   | atan    | atan2pi  |
| sinh   | cosh   | tanh    |          |
| asinh  | acosh  | atanh   |          |
| sinpi  | cospi  | tanpi   |          |
| asinpi | acospi | atanpi  |          |

Additionally, the following functions are supported:

| Exponential & Logarithmic | Power & Root | Rounding & Remainder | Miscellaneous |
| ------------------------- | ------------ | -------------------- | ------------- |
| exp                       | cbrt         | ceil                 | copysign      |
| exp2                      | pow          | floor                | fabs          |
| exp10                     | pown         | fmod                 | fdim          |
| expm1                     | powr         | remainder            | gamma         |
| log                       | sqrt         | rint                 | hypot         |
| log1p                     | rsqrt        | trunc                | ilogb         |
| log2                      | rootn        |                      | ldexp         |
| log10                     |              |                      | lgamma        |
|                           |              |                      | nextafter     |
|                           |              |                      | erf           |
|                           |              |                      | erfc          |

Use `int()` and `float()` to convert numeric types.

Evaluating the model from Python, with `ivp(t, x)`, `evaluate_rhs` or SciPy's `solve_ivp`, runs Python versions of these functions. Some differ from the device: `remainder(7, 4)` gives 3 on the host and −1 on the device, `round(2.5)` gives 2 and 3, `ilogb(0.75)` gives 0 and −1, `nextafter(1, 2)` stays 1.0 on the host, and `rootn(-8, 3)` raises on the host and gives −2 on the device. Compare one step from both before relying on host values.

```py run source
from clode import OpenCLConverter, exp

def get_rhs(
    t: float,
    variables: list[float],
    parameters: list[float],
    derivatives: list[float],
    aux: list[float],
    wiener: list[float],
) -> None:
    x: float = variables[0]
    y: float = variables[1]
    p1: int = int(parameters[0])

    derivatives[0] = (x - y) / exp(y)
    derivatives[1] = -x ** p1


converter = OpenCLConverter()
print(converter.convert_to_opencl(get_rhs))
```

## Specifying helper functions

Define a repeated calculation once and pass the helper to the model converter.

```py run source
from clode import OpenCLConverter

def helper_function(x: float, y: float) -> float:
    return (x + y) / y

def get_rhs(t: float,
            variables: list[float],
            parameters: list[float],
            derivatives: list[float],
            aux: list[float],
            wiener: list[float]) -> None:
    x: float = variables[0]
    y: float = variables[1]

    derivatives[0] = helper_function(x, y)
    derivatives[1] = 0.0

converter = OpenCLConverter()
converter.convert_to_opencl(helper_function)
print(converter.convert_to_opencl(get_rhs))
```

Supply helpers in dependency order, with each helper before any function that calls it.

```python
import clode

simulator = clode.TrajectorySimulator(
    rhs_equation=get_rhs,
    variables={"x": 0.0, "y": 2.0},
    parameters={"a": 1.0},
    supplementary_equations=[helper_function],
    t_span=(0, 10),
    dt=0.01,
)
```
