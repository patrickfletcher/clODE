<div id="spike-counting-simulation-example"></div>

# Count voltage peaks across a parameter grid

Which combinations of calcium conductance ($g_{Ca}$) and calcium pump rate ($k_{PMCA}$) produce bursts with several voltage peaks? This example uses a model of pseudo-plateau bursting related to the Chay–Keizer beta-cell model. Its three variables are voltage $v$, potassium channel activation $n$ and calcium concentration $c$.

The [normalized Schmitt observer](observers.md#how-detection-works) uses two voltage levels to identify bursts. We plot the **largest number of voltage maxima between successive up transitions**. Each complete interval includes the down phase. This count depends on the detector, integration step and observation window.

## Measure the ensemble

The first solve advances the model past an initial transient. The detector then estimates its levels in a calibration pass. It returns to the post-transient state to count up to 50 up transitions per member. The separate trajectory solve illustrates the voltage at four selected parameter pairs. The [runtime notes](install.md#known-runtime-issues) describe devices with known limitations for this workload.

```py run source
import matplotlib.pyplot as plt
import numpy as np
from typing import List

import clode
from clode import exp

def get_rhs(
    t: float,
    x: List[float],
    p: List[float],
    dx: List[float],
    aux: List[float],
    w: List[float],
) -> None:
    v: float = x[0]
    n: float = x[1]
    c: float = x[2]

    gca: float = p[0]
    gkca: float = p[1]
    kpmca: float = p[2]
    gk: float = 3500.0

    vca: float = 25.0
    vk: float = -75.0
    cm: float = 5300.0
    alpha: float = 4.5e-6
    fcyt: float = 0.01
    kd: float = 0.4
    vm: float = -20.0
    sm: float = 12.0
    vn: float = -16.0
    sn: float = 5.0
    taun: float = 20.0

    minf: float = 1.0/(1.0 + exp((vm - v)/sm))
    ninf: float = 1.0/(1.0 + exp((vn - v)/sn))
    omega: float = c**2/(c**2 + kd**2)

    ica: float = gca*minf*(v - vca)
    ik: float = gk*n*(v - vk)
    ikca: float = gkca*omega*(v - vk)

    dx[0] = -(ica + ik + ikca)/cm
    dx[1] = (ninf - n)/taun
    dx[2] = fcyt*(-alpha*ica - kpmca*c)

variables = {"v": -50.0, "n": 0.01, "c": 0.12}
parameters = {"gca": 1200.0, "gkca": 750.0, "kpmca": 0.1}

# set up the solver
t_span = (0.0, 30000.0)
integrator = clode.FeatureSimulator(
    rhs_equation=get_rhs,
    variables=variables,
    parameters=parameters,
    single_precision=True,
    t_span=t_span,
    stepper=clode.Stepper.dormand_prince,
    dt=0.001,
    dtmax=1.0,
    abstol=1e-6,
    reltol=1e-5,
    observer=clode.Observer.normalized_schmitt_trigger,
    observer_configuration=clode.SchmittTriggerConfig(
        event_var="v",
        feature_var="v",
        x_up_threshold=0.5,
        x_down_threshold=0.05,
        min_amp=1.0,
        max_event_count=50,
    ),
)
print(integrator.runtime_description)

nx, ny = 96, 96
gca = np.linspace(550.0, 1050.0, nx)
kpmca = np.linspace(0.095, 0.155, ny)
px, py = np.meshgrid(gca, kpmca)
integrator.set_ensemble(parameters={"gca": px, "kpmca": py})

integrator.transient()
ready = integrator.get_status() == clode.SolverStatus.COMPLETED
features = integrator.features()
status = integrator.get_status()
finished = (status == clode.SolverStatus.COMPLETED) | (
    status == clode.SolverStatus.TERMINAL_EVENT_REACHED
)
counts = features.get_var_count("event")
peaks = features.get_var_max("n maxima")
valid = ready & finished & (counts >= 2) & np.isfinite(peaks)

plt.pcolormesh(px, py, np.ma.masked_where(~valid, peaks),
               shading="nearest", vmin=0, vmax=12, cmap="viridis")
plt.colorbar(label="Maximum peaks per interval", extend="max")
plt.xlabel("gca")
plt.ylabel("kpmca")
plt.axis("tight")

points = np.array([[950, 0.145], [700, 0.105], [750, 0.125], [800, 0.142]])
for i, point in enumerate(points):
    plt.annotate(str(i), point, ha="center", va="center", fontsize=9,
                 bbox=dict(boxstyle="circle", fc="white", ec="black"))

plt.show()


# Illustrate the dynamics in separate runs.
integrator_traj = clode.TrajectorySimulator(
    rhs_equation=get_rhs,
    variables=variables,
    parameters=parameters,
    single_precision=True,
    t_span=t_span,
    stepper=clode.Stepper.dormand_prince,
    dt=0.001,
    dtmax=1.0,
    abstol=1e-6,
    reltol=1e-5,
    max_store=100_000,
    platform_id=integrator.platform_id,
    device_id=integrator.device_id,
)

traj_parameters = {"gca": points[:, 0], "kpmca": points[:, 1]}

integrator_traj.set_ensemble(parameters=traj_parameters)

integrator_traj.transient()
assert np.all(integrator_traj.get_status() == clode.SolverStatus.COMPLETED)
integrator_traj.set_tspan((0.0, 10000.0))
trajectories = integrator_traj.trajectory()
assert np.all(integrator_traj.get_status() == clode.SolverStatus.COMPLETED)

fig, ax = plt.subplots(4, 1, sharex=True, sharey=True)
for i, trajectory in enumerate(trajectories):
    ax[i].plot(trajectory.t / 1000.0, trajectory.x["v"])
    ax[i].text(0.02, 0.8, str(i), transform=ax[i].transAxes,
               bbox=dict(boxstyle="circle", fc="white", ec="black"))

fig.supylabel("Voltage (mV)")
ax[-1].set_xlabel("Time (s)")
plt.show()
```

<div id="output"></div>

## Interpret the plots

The grid has shape `(ny, nx)`. Cell `[iy, ix]` describes `kpmca[iy]` and `gca[ix]`. A blank cell means the solve or transient stopped unexpectedly, the count did not yield a complete interval, or the peak statistic was nonfinite. Inspect `ready`, `status` and `counts` before calling a cell silent. The color scale saturates at 12.

The numbered parameters need not lie on grid nodes. The traces show a shorter interval with a new time origin after the transient. This reset is appropriate for the autonomous model here. To investigate a particular cell, use its exact parameter pair, initial conditions, time window and measurement rule.

A sharp color change suggests a region to inspect with smaller steps, longer windows or bifurcation analysis. The map alone cannot establish chaos or locate a bifurcation.
