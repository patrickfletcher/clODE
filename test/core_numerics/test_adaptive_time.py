"""Adaptive trial acceptance, step bounds and solver state across windows."""

from __future__ import annotations

from math import sqrt
from typing import List

import numpy as np
import pytest

import clode
from test.core_numerics.helpers import (
    device_kwargs_for_tests,
    make_simulator,
    make_trajectory_simulator,
)
from test.core_numerics.reference import stable_linear_state


@pytest.fixture(params=[clode.Stepper.bs23, clode.Stepper.dormand_prince])
def stepper(request: pytest.FixtureRequest) -> clode.Stepper:
    return request.param


@pytest.mark.parametrize("single_precision", [True, False])
def test_short_window_limits_first_step_and_continuation(
    stepper: clode.Stepper, single_precision: bool
) -> None:
    duration = 0.0625
    sim = make_simulator(
        "stable_linear", stepper=stepper, t_span=(0.0, duration),
        dt=0.25, dtmax=0.5, max_steps=1, single_precision=single_precision,
    )
    sim.set_ensemble(parameters={"a": [0.125], "b": [0.0625]})

    for end in (duration, 2 * duration):
        sim.transient()
        assert sim.get_status().item() == clode.SolverStatus.COMPLETED
        assert sim.get_final_time().item() == end
        assert sim.get_step_count().item() == 1
        assert sim.get_last_accepted_dt().item() == duration
        # The next proposal may grow. The next window still limits the actual step.
        assert duration < sim.get_dt().item() <= 0.5
        np.testing.assert_allclose(
            sim.get_final_state()[0], stable_linear_state(end, a=0.125, b=0.0625),
            atol=5e-7, rtol=0.0,
        )


@pytest.mark.parametrize("single_precision", [True, False])
def test_negative_time_preserves_first_step_across_zero(
    stepper: clode.Stepper, single_precision: bool
) -> None:
    sim = make_trajectory_simulator(
        "stable_linear", stepper=stepper, t_span=(-0.03125, 0.03125),
        dt=0.03125, dtmax=2.0, max_store=3, single_precision=single_precision,
    )
    trace = sim.trajectory()
    assert sim.get_status().item() == clode.SolverStatus.COMPLETED
    np.testing.assert_array_equal(trace.t, [-0.03125, 0.0, 0.03125])
    assert sim.get_last_accepted_dt().item() == 0.03125


def clock_rhs(
    t: float, x: List[float], p: List[float], dx: List[float],
    aux: List[float], w: List[float],
) -> None:
    dx[0] = p[0] * t


@pytest.mark.parametrize("first, end", [(0.01, 0.05), (0.11, 0.4)])
def test_final_stage_uses_target_when_adding_remainder_rounds_away(
    stepper: clode.Stepper, first: float, end: float
) -> None:
    # In float32, first + (end - first) rounds one spacing below or above end.
    # A time-dependent derivative exposes a mismatch even if tf is corrected later.
    sim = clode.TrajectorySimulator(
        rhs_equation=clock_rhs,
        variables={"x": 0.0}, parameters={"scale": 1.0},
        stepper=stepper, dt=first, dtmax=1.0, t_span=(0.0, end),
        max_store=3, single_precision=True, **device_kwargs_for_tests(),
    )
    trace = sim.trajectory()
    assert sim.get_status().item() == clode.SolverStatus.COMPLETED
    np.testing.assert_array_equal(trace.t, np.float32([0.0, first, end]))
    np.testing.assert_array_equal(trace.dx["x"], trace.t)
    assert sim.get_last_accepted_dt().item() == np.float32(end) - np.float32(first)


def test_short_remainder_and_dtmax_take_priority_over_minimum_step(
    stepper: clode.Stepper,
) -> None:
    # float32 spacing here is 1/16. Both dtmax and the final remainder
    # are smaller than the controller's usual minimum of 16 spacings.
    origin = 2.0**19
    sim = make_trajectory_simulator(
        "stable_linear", stepper=stepper, t_span=(origin, origin + 0.3125),
        dt=0.5, dtmax=0.25, max_store=3, single_precision=True,
    )
    sim.set_ensemble(parameters={"a": [0.125], "b": [0.0625]})
    trace = sim.trajectory()
    assert sim.get_status().item() == clode.SolverStatus.COMPLETED
    np.testing.assert_array_equal(trace.t, [origin, origin + 0.25, origin + 0.3125])
    assert sim.get_last_accepted_dt().item() == 0.0625
    assert sim.get_dt().item() == 0.25


def test_rejected_short_step_preserves_initial_state(stepper: clode.Stepper) -> None:
    origin = 2.0**19
    sim = make_trajectory_simulator(
        "stable_linear", stepper=stepper, t_span=(origin, origin + 0.125),
        dt=0.5, dtmax=0.5, max_store=3, single_precision=True,
        reltol=1e-6, abstol=1e-7,
    )
    sim.set_ensemble(parameters={"a": [16.0]})
    trace = sim.trajectory(update_x0=False)
    assert sim.get_status().item() == clode.SolverStatus.STEPPER_FAILED
    assert sim.get_step_count().item() == 0
    assert sim.get_last_accepted_dt().item() == 0.0
    assert sim.get_final_time().item() == origin
    np.testing.assert_array_equal(sim.get_final_state()[0], stable_linear_state(0.0))
    np.testing.assert_array_equal(trace.t, [origin])


def test_rejected_trial_can_retry_within_window(stepper: clode.Stepper) -> None:
    sim = make_trajectory_simulator(
        "stable_linear", stepper=stepper, t_span=(0.0, 1.0), dt=2.0, dtmax=2.0,
        reltol=1e-6, abstol=1e-7, max_steps=256, max_store=257,
    )
    trace = sim.trajectory()
    assert sim.get_status().item() == clode.SolverStatus.COMPLETED
    assert len(trace.t) > 2
    assert np.all(np.diff(trace.t) > 0.0)
    assert trace.t[-1] == 1.0
    assert sim.get_step_count().item() == len(trace.t) - 1
    np.testing.assert_allclose(
        sim.get_final_state()[0], stable_linear_state(1.0), atol=3e-6, rtol=0.0,
    )


@pytest.mark.parametrize("single_precision", [True, False])
def test_nonfinite_trials_retry_or_stop_at_last_accepted_state(
    stepper: clode.Stepper, single_precision: bool
) -> None:
    # All inputs and initial slopes are finite. The second member overflows
    # on the first trial. Use a rate of 17 so halving the step cannot
    # hit the BS23 estimator's zero at rate * dt = 1. The third member
    # overflows even at the minimum step.
    large = float(np.finfo(np.float32 if single_precision else np.float64).max) / 384
    sim = make_trajectory_simulator(
        "stable_linear", stepper=stepper, t_span=(1.0, 2.0), dt=1.0,
        reltol=1e-5, abstol=1e-7, max_store=1025, max_steps=1024,
        single_precision=single_precision,
    )
    sim.set_ensemble(
        variables={"x": [2.0, large, 2.0]},
        parameters={"a": [0.05, 17.0, large], "b": [0.05] * 3},
    )
    traces = sim.trajectory(update_x0=False)
    np.testing.assert_array_equal(
        sim.get_status(),
        [
            clode.SolverStatus.COMPLETED,
            clode.SolverStatus.COMPLETED,
            clode.SolverStatus.STEPPER_FAILED,
        ],
    )
    np.testing.assert_array_equal(sim.get_final_time(), [2.0, 2.0, 1.0])
    assert sim.get_step_count()[1] > 1
    assert sim.get_step_count()[2] == sim.get_last_accepted_dt()[2] == 0
    np.testing.assert_array_equal(traces[2].t, [1.0])
    np.testing.assert_array_equal(sim.get_final_state()[2], [2.0, -1.5])
    for index, (x0, rate) in enumerate([(2.0, 0.05), (large, 17.0)]):
        assert np.isfinite(traces[index].x["x"]).all()
        assert np.isfinite(traces[index].dx["x"]).all()
        np.testing.assert_allclose(
            sim.get_final_state()[index], stable_linear_state(1.0, x0=x0, a=rate, b=0.05),
            rtol=5e-4, atol=0.0,
        )


def limited_rhs(
    t: float, x: List[float], p: List[float], dx: List[float],
    aux: List[float], w: List[float],
) -> None:
    dx[0] = sqrt(p[0] - t)


def test_nonfinite_slope_preserves_previous_sample(stepper: clode.Stepper) -> None:
    # The second endpoint lies outside the RHS domain. At this origin
    # dtmax is below the usual step floor, so no smaller retry is possible.
    origin = 2.0**19
    sim = clode.TrajectorySimulator(
        rhs_equation=limited_rhs, variables={"x": 1.0},
        parameters={"limit": origin + 0.4375}, stepper=stepper,
        dt=0.25, dtmax=0.25, t_span=(origin, origin + 0.5), abstol=0.01,
        max_store=3, single_precision=True, **device_kwargs_for_tests(),
    )
    trace = sim.trajectory(update_x0=False)
    assert sim.get_status().item() == clode.SolverStatus.STEPPER_FAILED
    assert sim.get_step_count().item() == 1
    assert sim.get_last_accepted_dt().item() == 0.25
    np.testing.assert_array_equal(trace.t, [origin, origin + 0.25])
    assert sim.get_final_time().item() == trace.t[-1]
    assert sim.get_final_state().item() == trace.x["x"][-1]
    assert np.isfinite(trace.dx["x"]).all()
