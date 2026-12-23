"""Event placement on grids with known stationary points and exact hits."""

from typing import List

import numpy as np
import pytest

import clode
from test.core_numerics.helpers import device_kwargs_for_tests


def cubic_turns(
    t: float, x: List[float], p: List[float], dx: List[float],
    aux: List[float], w: List[float],
) -> None:
    u: float = t - 5.0
    dx[0] = p[0] * (0.1875 - 3.0 * u * u)
    dx[1] = 1.0
    aux[0] = 2.0 * t


@pytest.mark.parametrize("step", [1.0, 0.5, 0.125])
def test_local_maximum_stays_in_slope_bracket(step: float) -> None:
    # x = 3u/16 - u^3 peaks at 5.25. At step 1 the samples at 4,5,6
    # are collinear. Selecting the largest one puts the peak before a trough.
    sim = clode.FeatureSimulator(
        rhs_equation=cubic_turns,
        variables={"x": 7.625, "clock": 3.0},
        parameters={"sign": 1.0},
        aux=["twice"],
        observer=clode.Observer.local_max,
        observer_configuration=clode.LocalMaximumConfig(
            event_var="x", max_event_count=1, max_event_timestamps=1,
        ),
        stepper=clode.Stepper.rk4,
        dt=step,
        dtmax=step,
        t_span=(3.0, 7.0),
        **device_kwargs_for_tests(),
    )
    out = sim.features()
    assert out is not None
    np.testing.assert_array_equal(out.get_var_count("event"), 1)
    np.testing.assert_allclose(out.get_timestamps("local maximum"), 5.25, atol=2e-5)
    for key, expected in [("value", 0.03125), ("clock", 5.25), ("twice", 10.5)]:
        np.testing.assert_allclose(
            out.get_event_data("local maximum", type=key), expected, atol=4e-5,
        )
    # Detection needs a confirming sample. Do not stop at the interpolated time.
    np.testing.assert_array_equal(sim.get_step_count(), int(2.25 / step) + 1)


def test_first_step_reversal_and_following_minimum() -> None:
    # Mirror the cubic. Its maximum is bracketed by the starting point
    # and the first accepted endpoint. The next step brackets a minimum.
    sim = clode.FeatureSimulator(
        rhs_equation=cubic_turns,
        variables={"x": -0.8125, "clock": 4.0},
        parameters={"sign": -1.0},
        aux=["twice"],
        observer=clode.Observer.local_max,
        observer_configuration=clode.LocalMaximumConfig(event_var="x", max_event_timestamps=2),
        stepper=clode.Stepper.rk4,
        dt=1.0,
        dtmax=1.0,
        t_span=(4.0, 6.0),
        **device_kwargs_for_tests(),
    )
    out = sim.features()
    assert out is not None
    np.testing.assert_array_equal(out.get_var_count("event"), 1)
    for stream, t, value in [("local maximum", 4.75, 0.03125), ("local minimum", 5.25, -0.03125)]:
        np.testing.assert_allclose(out.get_timestamps(stream), t, atol=2e-5)
        np.testing.assert_allclose(out.get_event_data(stream, type="value"), value, atol=2e-5)
        np.testing.assert_allclose(out.get_event_data(stream, type="twice"), 2 * t, atol=4e-5)


def ramp(
    t: float, x: List[float], p: List[float], dx: List[float],
    aux: List[float], w: List[float],
) -> None:
    dx[0] = p[0]


def test_neighborhood_anchor_on_sampled_level() -> None:
    # Warmup sees -1 through -5. The first sample below -3 is -4.
    # The normalized radius is 0.1, so exit is 0.4 after the anchor.
    sim = clode.FeatureSimulator(
        rhs_equation=ramp,
        variables={"x": 0.0},
        parameters={"velocity": -1.0},
        observer=clode.Observer.normalized_neighborhood_return,
        observer_configuration=clode.NeighborhoodReturnConfig(
            event_var="x", anchor_threshold=0.5, radius=0.1, max_event_timestamps=1,
        ),
        stepper=clode.Stepper.rk4,
        dt=1.0,
        dtmax=1.0,
        t_span=(0.0, 5.0),
        **device_kwargs_for_tests(),
    )
    out = sim.features()
    assert out is not None
    np.testing.assert_array_equal(out.get_var_count("event"), 1)
    np.testing.assert_allclose(out.get_timestamps("event"), 4.4, atol=1e-5)


def returning_parabola(
    t: float, x: List[float], p: List[float], dx: List[float],
    aux: List[float], w: List[float],
) -> None:
    dx[0] = p[0] * (1.0 - t)


@pytest.mark.parametrize("stepper", [clode.Stepper.bs23, clode.Stepper.dormand_prince])
def test_adaptive_observer_excludes_crossing_after_window(stepper: clode.Stepper) -> None:
    # x = t(2-t) crosses 3/4 at t = 1/2, beyond the requested window.
    sim = clode.FeatureSimulator(
        rhs_equation=returning_parabola,
        variables={"x": 0.0},
        parameters={"scale": 2.0},
        observer=clode.Observer.threshold_crossing,
        observer_configuration=clode.ThresholdCrossingConfig(
            event_var="x", threshold=0.75, direction="either", max_event_timestamps=1,
        ),
        stepper=stepper,
        dt=1.0,
        dtmax=1.0,
        t_span=(0.0, 0.25),
        **device_kwargs_for_tests(),
    )
    out = sim.features()
    assert out is not None
    np.testing.assert_array_equal(out.get_var_count("event"), 0)
    assert sim.get_status().item() == clode.SolverStatus.COMPLETED
    assert sim.get_final_time().item() == 0.25
    assert sim.get_final_state().item() == pytest.approx(0.4375)


def test_primary_event_at_zero_and_later_event_are_retained() -> None:
    # x = t(2-t) departs from zero twice in opposite directions.
    sim = clode.FeatureSimulator(
        rhs_equation=returning_parabola,
        variables={"x": 0.0},
        parameters={"scale": 2.0},
        observer=clode.Observer.threshold_crossing,
        observer_configuration=clode.ThresholdCrossingConfig(
            event_var="x", threshold=0.0, direction="either", max_event_timestamps=3,
        ),
        stepper=clode.Stepper.heun,
        dt=0.5,
        dtmax=0.5,
        t_span=(0.0, 3.0),
        **device_kwargs_for_tests(),
    )
    out = sim.features()
    assert out is not None
    np.testing.assert_array_equal(out.get_var_count("event"), 2)
    np.testing.assert_array_equal(out.get_timestamps("event"), [0.0, 2.0])
    np.testing.assert_array_equal(out.get_event_data("event", type="x"), [0.0, 0.0])


def test_neighborhood_touch_from_below_does_not_set_anchor() -> None:
    sim = clode.FeatureSimulator(
        rhs_equation=returning_parabola,
        variables={"x": 0.0},
        parameters={"scale": 2.0},
        observer=clode.Observer.normalized_neighborhood_return,
        observer_configuration=clode.NeighborhoodReturnConfig(
            event_var="x", anchor_threshold=1.0, radius=0.1,
        ),
        stepper=clode.Stepper.heun,
        dt=0.5,
        dtmax=0.5,
        t_span=(0.0, 3.0),
        **device_kwargs_for_tests(),
    )
    out = sim.features()
    assert out is not None
    np.testing.assert_array_equal(out.get_var_count("event"), 0)
