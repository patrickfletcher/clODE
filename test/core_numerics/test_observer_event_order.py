from math import cos
from typing import List

import numpy as np
import pytest

import clode
from test.core_numerics.helpers import device_kwargs_for_tests


def sine_and_parabola(
    t: float, x_: List[float], p_: List[float], dx_: List[float],
    aux_: List[float], w_: List[float],
) -> None:
    dx_[0] = cos(t)
    dx_[1] = 2.0 * p_[0] * (t - p_[1])


@pytest.mark.parametrize(
    "observer",
    [
        clode.Observer.threshold_crossing,
        clode.Observer.normalized_threshold_crossing,
        clode.Observer.schmitt_trigger,
        clode.Observer.normalized_schmitt_trigger,
    ],
)
def test_extremum_and_crossing_on_same_step(observer: clode.Observer) -> None:
    # Up crossings near 0.524 and 6.807. The first two turns share the
    # closing step. The third shares the opening step, then crosses a chunk.
    schmitt = observer in (clode.Observer.schmitt_trigger, clode.Observer.normalized_schmitt_trigger)
    normalized = observer in (
        clode.Observer.normalized_threshold_crossing, clode.Observer.normalized_schmitt_trigger,
    )
    config = (
        clode.SchmittTriggerConfig(
            event_var="x", feature_var="y", max_event_timestamps=0,
            x_up_threshold=0.75 if normalized else 0.5,
            x_down_threshold=0.25 if normalized else -0.5,
        )
        if schmitt else clode.ThresholdCrossingConfig(
            event_var="x", feature_var="y", max_event_timestamps=0,
            threshold=0.75 if normalized else 0.5,
        )
    )
    sim = clode.FeatureSimulator(
        rhs_equation=sine_and_parabola,
        variables={"x": 0.0, "y": 0.0},
        parameters={"sign": 1.0, "center": 0.625},
        observer=observer,
        observer_configuration=config,
        stepper=clode.Stepper.rk4,
        dt=0.25,
        dtmax=0.25,
        t_span=(0.0, 5.0),
        **device_kwargs_for_tests(),
    )
    centers = np.array([6.78125, 6.875, 0.625])
    sim.set_ensemble(parameters={
        "sign": np.repeat([-1.0, 1.0], 3),
        "center": np.tile(centers, 2),
    })
    sim.features()
    out = sim.features()
    assert out is not None
    np.testing.assert_array_equal(sim.get_status(), clode.SolverStatus.COMPLETED)
    np.testing.assert_array_equal(out.get_var_count("event"), 2)
    for stat in (out.get_var_min, out.get_var_mean, out.get_var_max):
        np.testing.assert_array_equal(stat("n maxima"), [1, 0, 1, 0, 0, 0])
        if schmitt:
            dips = stat("active dip")
            np.testing.assert_array_equal(np.isfinite(dips), [False, False, False, True, False, True])
            assert 0.0 < dips[3] < 0.1 and 37.0 < dips[5] < 40.0
