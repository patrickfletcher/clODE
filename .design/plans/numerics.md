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
| PI and PID controllers | Smoother step changes and fewer rejected steps. The `soderlind-controller` branch has an early attempt. | Saved error history for each member |
| Other explicit pairs | Better accuracy for the work. HE12 and Cash–Karp headers already exist, but neither is a registered stepper. | Coefficients checked against published tableaux, or generated from them |
| Dense output between steps | Interpolating accepted states would give output at requested times without extra steps. Hermite interpolation between endpoints reuses the stored slopes. Some methods have their own interpolant. | Decide how accurate it has to be. Never use a deterministic interpolant for a Brownian path, and check the order against an exact solution |
| Low-storage explicit methods | Fewer registers for larger models | A footprint comparison |
| Stabilized explicit methods, such as RKC | Larger stable steps without a Jacobian. [One GPU study](https://arxiv.org/abs/1309.2710) found them effective for moderately stiff chemistry. | An estimate of the fastest rate |
| Linearly implicit (Rosenbrock) methods | Stiff models without a nonlinear iteration | A Jacobian and a small linear solve |
| Fully implicit methods | Very stiff models | A Jacobian, a nonlinear solve and failure rules |
| Exponential and multistep methods | Possible fits for some models | More reading |
| Higher-order stochastic methods | Better accuracy than Euler–Maruyama | Tests on problems with known statistics |

## Jacobians

Automatic differentiation is a large task with established packages, so the preferred route is to use one. clODE could accept a Jacobian function from the user or from such a package, check it against differences and compile it with the model. A [shared model representation](models.md#a-shared-model-representation) might make that easier.

An analytic Jacobian matters more on a GPU. In [one comparison](https://arxiv.org/abs/1607.03884), finite differences slowed GPU integration far more than they slowed a CPU.

## Controllers on a GPU

The error norm today is the largest componentwise scaled error, so one stiff component can dominate. Keep it when comparing controllers, or the comparison confuses two changes. A PI or PID controller needs per-member error history, and a restart rule for a member that rejects a step or starts a new window. Both belong with the [shared loop](unified-solver.md#what-the-loop-must-support) and with [continuation](../reference/continuation.md).

## Finite checks in the step loop

A solver that stops at the first nonfinite state needs a check every step. It also needs the failed member's state, time, noise and event history to stay as they were. The cost depends strongly on the device. On a shared machine (0.10.0), 4,096 Hopf oscillators over 1,024 steps with a branching check of state and slope and a rollback took the following multiple of the stock time (median of 15 interleaved warmed calls, no downloads timed). Final states were identical.

| Device | Precision | Euler | RK4 |
| --- | --- | --- | --- |
| NVIDIA RTX A4000 | single | 1.18 | 1.11 |
| NVIDIA RTX A4000 | double | 1.01 | 1.00 |
| Intel i9-11950H CPU | single | 4.48 | 6.83 |
| Intel i9-11950H CPU | double | 2.74 | 4.24 |

The Intel build log reported a vectorized loop for the stock kernel and none with the branch, and a masked rollback did not recover the speed. Treat these as a reason to compare an accumulated invalid flag and vector-friendly loop exits on larger models, not as a general speed claim. Checking only candidates, end slopes and errors does not check every stage, and no sampler can see a singularity between stages. See the [blow-up entry](../known-issues.md#a-blow-up-can-be-reported-as-completed).

## Time means

[Time means](../known-issues.md#time-means-use-the-end-of-each-step) need a second-order rule. Compare these on a transient with adaptive steps, then use one.

| Rule | Needs | Caution |
| --- | --- | --- |
| Trapezoid | The previous sample, which event observers already keep and `summary` doesn't | Second order only |
| Trapezoid corrected by the slope difference, `h²(dx_prev − dx)/12` | The previous sample and slope | Slopes of a stochastic model include noise. Use the plain trapezoid there, and for auxiliaries. |
| The mean as one more integrated state | One extra state under error control | It changes the accepted steps |

In the decay test of that known issue, the corrected trapezoid was within 0.001%.

## Tolerances

Error control divides by `abstol / reltol`. Validate tolerances in the solver's precision: finite, nonnegative and at least one positive, with a ratio the precision can represent. See the [known issue](../known-issues.md#adaptive-error-control-can-switch-off) and the [numerical safeguards](../reference/numerics.md).

## Order of work

1. Add the test problems and record how today's methods do.
2. Compare controllers with the method held fixed.
3. Measure the [device footprint](kernels.md#questions-to-answer) of today's methods, so we know what room is left.
4. Try one stabilized explicit method and one linearly implicit method on the same problems.
5. Decide whether fully implicit methods are worth it.

Settings for each method need [a home](../decisions.md#settings-for-one-method) before a new family becomes public. See the [numerical safeguards](../reference/numerics.md#when-assessing-new-methods) and [validation guide](../reference/validation.md) when comparing.
