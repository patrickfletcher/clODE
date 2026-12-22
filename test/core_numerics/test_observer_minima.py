from math import cos, pi, sin
from typing import List

import numpy as np
import pytest

import clode
from test.core_numerics.helpers import device_kwargs_for_tests


def two_frequencies(
    t: float, x_: List[float], p_: List[float], dx_: List[float],
    aux_: List[float], w_: List[float],
) -> None:
    dx_[0] = cos(t)
    dx_[1] = p_[0] * cos(0.5 * t) + p_[1]


@pytest.mark.parametrize("floor, expected", [(0.0, [2, 2]), (0.002, [0, 2])])
def test_normalized_schmitt_min_amp_gates_trigger_range(floor, expected) -> None:
    # Both rows measure the same large feature x = sin(t). Their triggers
    # y = 2 * scale * sin(t/2) span 0.001 and 2 in absolute units.
    sim = clode.FeatureSimulator(
        rhs_equation=two_frequencies,
        variables={"x": 0.0, "y": 0.0},
        parameters={"scale": 0.5, "slope": 0.0},
        observer=clode.Observer.normalized_schmitt_trigger,
        observer_configuration=clode.SchmittTriggerConfig(
            event_var="y", feature_var="x", min_amp=floor,
            x_up_threshold=0.75, x_down_threshold=0.25,
            max_event_timestamps=0,
        ),
        stepper=clode.Stepper.rk4,
        dt=0.03125,
        dtmax=0.03125,
        t_span=(0.0, 8 * pi),
        **device_kwargs_for_tests(),
    )
    sim.set_ensemble(parameters={"scale": np.array([0.00025, 0.5])})
    out = sim.features()
    assert out is not None
    np.testing.assert_array_equal(sim.get_status(), clode.SolverStatus.COMPLETED)
    np.testing.assert_array_equal(out.get_var_count("event"), expected)


@pytest.mark.parametrize(
    "observer, up, down, gate",
    [
        (clode.Observer.schmitt_trigger, 0.5, -0.5, None),
        (clode.Observer.normalized_schmitt_trigger, 0.75, 0.25, 0.4),
    ],
)
def test_schmitt_dip_uses_only_new_minima(observer, up, down, gate) -> None:
    # x = sin(t) triggers six ups. y = +/-sin(t/2) has a minimum in
    # alternating intervals, while the ramp and constant have none.
    sim = clode.FeatureSimulator(
        rhs_equation=two_frequencies,
        variables={"x": 0.0, "y": 0.0},
        parameters={"scale": 0.5, "slope": 0.0},
        observer=observer,
        observer_configuration=clode.SchmittTriggerConfig(
            event_var="x",
            feature_var="y",
            x_up_threshold=up,
            x_down_threshold=down,
            dx_up_threshold=gate,
            dx_down_threshold=gate,
            max_event_timestamps=0,
        ),
        stepper=clode.Stepper.rk4,
        dt=0.03125,
        dtmax=0.03125,
        t_span=(0.0, 18.0),
        **device_kwargs_for_tests(),
    )
    sim.set_ensemble(parameters={
        "scale": np.array([0.5, -0.5, 0.0, 0.0]),
        "slope": np.array([0.0, 0.0, 1.0, 0.0]),
    })
    # Split after the minimum at 5*pi but before the next up.
    sim.features()
    out = sim.features()
    assert out is not None
    np.testing.assert_array_equal(sim.get_status(), clode.SolverStatus.COMPLETED)
    np.testing.assert_array_equal(out.get_var_count("event"), 6)
    np.testing.assert_allclose(out.get_var_mean("period"), 2 * pi, atol=2e-4)
    np.testing.assert_allclose(out.get_var_mean("amplitude"), [2, 2, 0, 0], atol=2e-4)
    dip = 1 + sin(pi / 12)
    for stat in (out.get_var_min, out.get_var_mean, out.get_var_max):
        np.testing.assert_allclose(stat("active dip"), [dip, dip, np.nan, np.nan], atol=2e-4)


def two_peaks(
    t: float, x_: List[float], p_: List[float], dx_: List[float],
    aux_: List[float], w_: List[float],
) -> None:
    s: float = t - p_[0]
    # Optionally flatten a small interval around the trough.
    gate: float = min(1.0, max(0.0, 16.0 * s * s - p_[1]))
    dx_[0] = gate * s * (2.0 - s * s)


def test_local_max_requires_a_detected_minimum_for_amplitude() -> None:
    # x = s^2 - s^4/4 + const for the first two members. The trough
    # falls on a sample, between samples, then on a multi-sample plateau.
    sim = clode.FeatureSimulator(
        rhs_equation=two_peaks,
        variables={"x": -11.25},
        parameters={"center": 3.0, "plateau": -1.0},
        observer=clode.Observer.local_max,
        observer_configuration=clode.LocalMaximumConfig(event_var="x", max_event_timestamps=2),
        stepper=clode.Stepper.rk4,
        dt=0.25,
        dtmax=0.25,
        t_span=(0.0, 6.0),
        **device_kwargs_for_tests(),
    )
    sim.set_ensemble(parameters={
        "center": np.array([3.0, 3.125, 3.0]),
        "plateau": np.array([-1.0, -1.0, 1.0]),
    })
    out = sim.features()
    assert out is not None
    np.testing.assert_array_equal(sim.get_status(), clode.SolverStatus.COMPLETED)
    np.testing.assert_array_equal(out.get_var_count("event"), 2)
    np.testing.assert_allclose(out.get_var_mean("IMI"), 2 * np.sqrt(2), atol=0.02)
    for stat in (out.get_var_min, out.get_var_mean, out.get_var_max):
        np.testing.assert_allclose(stat("amplitude"), [1.0, 1.0, np.nan], atol=0.01)


def three_peaks(
    t: float, x_: List[float], p_: List[float], dx_: List[float],
    aux_: List[float], w_: List[float],
) -> None:
    # A plateau over [3.75, 4.25] produces several consecutive zero slopes.
    s: float = t - 4.0
    gate: float = min(1.0, max(0.0, 16.0 * s * s - 1.0))
    dx_[0] = -p_[0] * gate * (t - 1.125) * (t - 2.125) * (t - 3.125) * s * (t - 5.125)


@pytest.mark.parametrize("observer", [o for o in clode.Observer if o != clode.Observer.summary])
def test_one_minimum_cannot_supply_two_amplitudes(observer: clode.Observer) -> None:
    # Only the minimum near 2.125 is isolated. The third peak must not
    # use that minimum a second time.
    sim = clode.FeatureSimulator(
        rhs_equation=three_peaks,
        variables={"x": 0.0},
        parameters={"scale": 1.0},
        observer=observer,
        observer_max_event_timestamps=4,
        stepper=clode.Stepper.rk4,
        dt=0.25,
        dtmax=0.25,
        t_span=(0.0, 6.0),
        **device_kwargs_for_tests(),
    )
    out = sim.features()
    assert out is not None
    np.testing.assert_array_equal(sim.get_status(), clode.SolverStatus.COMPLETED)
    # Integral of dx/dt from 2.125 to 3.125, allowing for peak interpolation.
    for stat in (out.get_var_min, out.get_var_mean, out.get_var_max):
        np.testing.assert_allclose(stat("amplitude"), 403 / 480, atol=0.01)


def sampled_turns(
    t: float, x_: List[float], p_: List[float], dx_: List[float],
    aux_: List[float], w_: List[float],
) -> None:
    s: float = t - 2.0
    dx_[0] = p_[0] * s * (1.0 - s * s) + p_[1] * s * s


@pytest.mark.parametrize("observer", [o for o in clode.Observer if o != clode.Observer.summary])
def test_isolated_zero_requires_a_reversal(observer: clode.Observer) -> None:
    # The quartic has peaks at 1 and 3 and a trough at 2. The monotone
    # cubics also have zero slope at 2 but neither reverses direction.
    sim = clode.FeatureSimulator(
        rhs_equation=sampled_turns,
        variables={"x": -2.0},
        parameters={"quartic": 1.0, "cubic": 0.0},
        observer=observer,
        observer_max_event_timestamps=3,
        stepper=clode.Stepper.rk4,
        dt=0.25,
        dtmax=0.25,
        t_span=(0.0, 2.0),
        **device_kwargs_for_tests(),
    )
    sim.set_ensemble(parameters={
        "quartic": np.array([1.0, 0.0, 0.0]),
        "cubic": np.array([0.0, -1.0, 1.0]),
    })
    # Split exactly at the flat sample. The next sample confirms the turn.
    sim.features()
    out = sim.features()
    assert out is not None
    np.testing.assert_array_equal(sim.get_status(), clode.SolverStatus.COMPLETED)
    if observer == clode.Observer.local_max:
        np.testing.assert_array_equal(out.get_var_count("event"), [2, 0, 0])
        np.testing.assert_allclose(out.get_var_mean("IMI"), [2, 0, 0], atol=1e-6)
    for stat in (out.get_var_min, out.get_var_mean, out.get_var_max):
        np.testing.assert_allclose(stat("amplitude"), [0.25, 0, 0], atol=1e-6)
