# Stochastic simulations

The stochastic Euler stepper implements Euler–Maruyama. Consider the Ornstein–Uhlenbeck process with unit relaxation rate.

$$
dX_t = (\mu-X_t)\,dt + \sigma\,dW_t
$$

For a step of width $h$, the Wiener increment has mean zero and variance $h$. clODE supplies `wiener[0]` as a standard normal draw divided by $\sqrt{h}$. Multiplying the derivative by $h$ gives the desired random increment. Include the noise coefficient once in the model. Only `Stepper.stochastic_euler` draws noise. With any other stepper `num_noise` has no effect on the result, because the noise terms are zero and the solve is deterministic.

The continuous process has stationary mean $\mu$ and variance $\sigma^2/2$. Compare those values with the ensemble after a long integration.

```py run source
import numpy as np
import matplotlib.pyplot as plt
import clode
from typing import List


def wiener_process(
        t: float,
        y: List[float],
        p: List[float],
        dy: List[float],
        aux: List[float],
        wiener: List[float],
) -> None:
    x: float = y[0]
    mu: float = p[0]
    sigma: float = p[1]
    noise: float = wiener[0]
    dx: float = mu - x + sigma * noise
    dy[0] = dx


variables = {"x": 0.0}
parameters = {"mu": 1.0, "sigma": 0.5}

t_span = (0.0, 20.0)

integrator = clode.Simulator(
    rhs_equation=wiener_process,
    variables=variables,
    parameters=parameters,
    num_noise=1,
    stepper=clode.Stepper.stochastic_euler,
    single_precision=True,
    t_span=t_span,
    dt=0.001,
)

integrator.set_repeat_ensemble(8192)
integrator.seed_rng(42)
integrator.transient()
assert np.all(integrator.get_status() == clode.SolverStatus.COMPLETED)

XF = integrator.get_final_state()

plt.hist(XF, 30)
plt.xlabel("x")
plt.show()

print(f"mean xf: {np.mean(XF) :0.5}")
print(f"simulation variance: {np.var(XF) :0.5}")
print(f"expected variance: {parameters['sigma'] ** 2 / 2 :0.5}")
```

For these parameters the reference mean is 1 and the variance is 0.125. A finite ensemble has sampling error, and the step size introduces discretization error. Compare several seeds or refine the step before interpreting a discrepancy. A fixed seed helps repeat a run on the same setup. See [what carries over between calls](continuation.md#what-continues-automatically) for how the stream advances.
