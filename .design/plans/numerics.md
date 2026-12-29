# Numerical methods

**Goal.** Go beyond basic explicit methods, using established algorithms and checking them on standard problems. Status is on the [roadmap](../roadmap.md#numerical-methods).

Today clODE has Euler, Heun, RK4, two adaptive explicit pairs and stochastic Euler. Feature detection runs inside each step on the device, so methods have to live in our kernels. We can still borrow published algorithms, coefficients and test problems.

## Test on known problems

Start here, because every later comparison needs it. Use problems with published equations, settings and reference solutions, as other solver packages do.

| Source | Useful for |
| --- | --- |
| [Test Set for IVP Solvers](https://archimede.uniba.it/~testset/testsetivpsolvers/) | Reference problems with documented solutions |
| [DifferentialEquations.jl problems](https://docs.sciml.ai/DiffEqDocs/stable/types/ode_types/) | Robertson, HIRES, OREGO, van der Pol and Pleiades, marked stiff or nonstiff |
| [SciML benchmarks](https://docs.sciml.ai/SciMLBenchmarksOutput/stable/) | Work against accuracy for many methods |
| [ORNL problem A1](../../test/test_ornl_thompson_a1.py) | Already in our tests |

Begin with one nonstiff problem, one moderately stiff and one very stiff. Record error, steps, failures, time and memory in single and double precision. Then run a mixed ensemble, because members that need different amounts of work can slow a GPU.

## Candidates

| Family | Why consider it | Needs |
| --- | --- | --- |
| PI and PID controllers | Smoother step changes and fewer rejected steps | Saved error history for each member |
| Other explicit pairs | Better accuracy for the work. HE12 and Cash–Karp headers already exist. | Coefficients checked against published tableaux |
| Low-storage explicit methods | Fewer registers for larger models | A footprint comparison |
| Stabilized explicit methods, such as RKC | Larger stable steps without a Jacobian. [One GPU study](https://arxiv.org/abs/1309.2710) found them effective for moderately stiff chemistry. | An estimate of the fastest rate |
| Linearly implicit (Rosenbrock) methods | Stiff models without a nonlinear iteration | A Jacobian and a small linear solve |
| Fully implicit methods | Very stiff models | A Jacobian, a nonlinear solve and failure rules |
| Exponential and multistep methods | Possible fits for some models | More reading |
| Higher-order stochastic methods | Better accuracy than Euler–Maruyama | Tests on problems with known statistics |

## Jacobians

Automatic differentiation is a large task with established packages, so the preferred route is to use one. clODE could accept a Jacobian function from the user or from such a package, check it against differences and compile it with the model. A [shared model representation](models.md#a-shared-model-representation) might make that easier.

An analytic Jacobian matters more on a GPU. In [one comparison](https://arxiv.org/abs/1607.03884), finite differences slowed GPU integration far more than they slowed a CPU.

## Order of work

1. Add the test problems and record how today's methods do.
2. Compare controllers with the method held fixed.
3. Measure the [device footprint](kernels.md#questions-to-answer) of today's methods, so we know what room is left.
4. Try one stabilized explicit method and one linearly implicit method on the same problems.
5. Decide whether fully implicit methods are worth it.

Settings for each method need [a home](../api.md#open) before a new family becomes public. See the [numerical safeguards](../reference/numerics.md#when-assessing-new-methods) and [validation guide](../reference/validation.md) when comparing.
