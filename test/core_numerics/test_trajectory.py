from __future__ import annotations

import math

import numpy as np
import pytest

import clode
from test.core_numerics.helpers import make_trajectory_simulator, structured_to_array
from test.core_numerics.reference import (
    fixed_step_stored_times,
    hopf_on_cycle_aux,
    hopf_on_cycle_derivative,
    hopf_on_cycle_state,
    stable_linear_aux,
    stable_linear_derivative,
    stable_linear_state,
)

FIXED_DT = 0.05
FIXED_MAX_STEPS = 64
FIXED_ATOL = 1e-6
ADAPTIVE_ATOL = 1e-5


def test_rk4_stable_linear_trajectory_matches_exact_samples() -> None:
    trajectory = make_trajectory_simulator(
        "stable_linear",
        stepper=clode.Stepper.rk4,
        t_span=(0.0, 1.0),
        dt=FIXED_DT,
        dtmax=FIXED_DT,
        max_steps=FIXED_MAX_STEPS,
        max_store=FIXED_MAX_STEPS,
        nout=1,
    ).trajectory()

    times = np.asarray(trajectory.t, dtype=np.float64)
    expected_state = stable_linear_state(times)
    expected_derivative = stable_linear_derivative(times)

    np.testing.assert_allclose(
        structured_to_array(trajectory, "x"),
        expected_state,
        atol=FIXED_ATOL,
        rtol=0.0,
    )
    np.testing.assert_allclose(
        structured_to_array(trajectory, "dx"),
        expected_derivative,
        atol=FIXED_ATOL,
        rtol=0.0,
    )


def test_rk4_linear_aux_trajectory_returns_exact_aux_samples() -> None:
    trajectory = make_trajectory_simulator(
        "stable_linear_aux",
        stepper=clode.Stepper.rk4,
        t_span=(0.0, 1.0),
        dt=FIXED_DT,
        dtmax=FIXED_DT,
        max_steps=FIXED_MAX_STEPS,
        max_store=FIXED_MAX_STEPS,
        nout=1,
    ).trajectory()

    times = np.asarray(trajectory.t, dtype=np.float64)
    expected_aux = stable_linear_aux(times)

    np.testing.assert_allclose(structured_to_array(trajectory, "aux"), expected_aux, atol=FIXED_ATOL, rtol=0.0)


def test_trajectory_nout_and_max_store_contract() -> None:
    simulator = make_trajectory_simulator(
        "stable_linear",
        stepper=clode.Stepper.rk4,
        t_span=(0.0, 1.0),
        dt=0.25,
        dtmax=0.25,
        max_steps=32,
        max_store=3,
        nout=2,
    )
    trajectory = simulator.trajectory()

    expected_times = fixed_step_stored_times(0.0, 1.0, 0.25, 2)

    np.testing.assert_allclose(np.asarray(trajectory.t, dtype=np.float64), expected_times, atol=0.0, rtol=0.0)
    assert simulator._trajectory_cache.n_stored is not None
    assert int(simulator._trajectory_cache.n_stored[0]) == len(expected_times)
    assert simulator.get_status().item() == clode.SolverStatus.COMPLETED


@pytest.mark.parametrize(
    "capacity, stride, budget, steps, status",
    [
        (1, 1, 16, 0, clode.SolverStatus.OUTPUT_CAPACITY_REACHED),
        (3, 1, 16, 2, clode.SolverStatus.OUTPUT_CAPACITY_REACHED),
        (4, 1, 16, 3, clode.SolverStatus.OUTPUT_CAPACITY_REACHED),
        (2, 2, 16, 2, clode.SolverStatus.OUTPUT_CAPACITY_REACHED),
        (2, 3, 16, 3, clode.SolverStatus.OUTPUT_CAPACITY_REACHED),
        (3, 1, 2, 2, clode.SolverStatus.MAX_STEPS_REACHED),
        (5, 1, 4, 4, clode.SolverStatus.COMPLETED),
        (3, 3, 16, 4, clode.SolverStatus.COMPLETED),
    ],
)
def test_trajectory_stop_reason_and_retained_samples(
    capacity, stride, budget, steps, status
) -> None:
    simulator = make_trajectory_simulator(
        "stable_linear_aux", stepper=clode.Stepper.rk4, t_span=(0.0, 1.0),
        dt=0.25, max_steps=budget, max_store=capacity, nout=stride,
    )
    trace = simulator.trajectory(update_x0=False)
    np.testing.assert_array_equal(trace.t, np.arange(0, steps + 1, stride) * 0.25)
    assert simulator.get_status().item() == status
    assert simulator.get_step_count().item() == steps
    assert simulator.get_final_time().item() == steps * 0.25
    assert simulator.get_last_accepted_dt().item() == (0.25 if steps else 0.0)


@pytest.mark.parametrize(
    "stepper, capacity", [(clode.Stepper.dormand_prince, 20), (clode.Stepper.bs23, 120)]
)
def test_adaptive_trajectory_capacity_is_per_member(stepper, capacity) -> None:
    simulator = make_trajectory_simulator(
        "stable_linear", stepper=stepper, t_span=(0.0, 2.0), dt=0.1, dtmax=0.5,
        abstol=1e-7, reltol=1e-6, max_steps=512, max_store=capacity,
    )
    # The faster decay needs more steps. Only the first member can finish.
    simulator.set_ensemble(parameters={"a": [0.25, 4.0]})
    complete, limited = simulator.trajectory()
    np.testing.assert_array_equal(
        simulator.get_status(),
        [clode.SolverStatus.COMPLETED, clode.SolverStatus.OUTPUT_CAPACITY_REACHED],
    )
    assert len(complete.t) < capacity == len(limited.t)
    assert complete.t[-1] == 2.0
    assert 0.0 < limited.t[-1] < 2.0
    np.testing.assert_array_equal(simulator.get_final_time(), [complete.t[-1], limited.t[-1]])
    np.testing.assert_array_equal(simulator.get_step_count(), [len(complete.t) - 1, capacity - 1])
    resumed = simulator.trajectory()
    assert resumed[0].t[0] == complete.t[-1]
    assert resumed[1].t[0] == limited.t[-1]


def test_trajectory_continues_from_capacity_stop_without_losing_a_sample() -> None:
    simulator = make_trajectory_simulator(
        "stable_linear_aux", stepper=clode.Stepper.rk4, t_span=(0.0, 1.0),
        dt=0.125, max_store=3, nout=2,
    )
    simulator.set_ensemble(parameters={"a": [0.5, 1.0]})
    first = simulator.trajectory()
    np.testing.assert_array_equal(simulator.get_status(), clode.SolverStatus.OUTPUT_CAPACITY_REACHED)
    np.testing.assert_array_equal(simulator.get_final_time(), 0.5)

    simulator.set_solver_parameters(max_store=5)
    second = simulator.trajectory()
    np.testing.assert_array_equal(simulator.get_status(), clode.SolverStatus.COMPLETED)
    np.testing.assert_array_equal(simulator.get_final_time(), 1.5)
    for before, after in zip(first, second):
        np.testing.assert_array_equal(before.t, [0.0, 0.25, 0.5])
        np.testing.assert_array_equal(after.t, [0.5, 0.75, 1.0, 1.25, 1.5])
        for field in ("x", "dx", "aux"):
            np.testing.assert_array_equal(
                structured_to_array(before, field)[-1], structured_to_array(after, field)[0]
            )


def test_dormand_prince_hopf_trajectory_matches_exact_cycle() -> None:
    trajectory = make_trajectory_simulator(
        "hopf_normal_form",
        stepper=clode.Stepper.dormand_prince,
        t_span=(0.0, 2.0 * math.pi),
        dt=0.05,
        dtmax=0.1,
        abstol=1e-7,
        reltol=1e-6,
        max_steps=2048,
        max_store=2048,
        nout=1,
    ).trajectory()

    times = np.asarray(trajectory.t, dtype=np.float64)
    expected_state = hopf_on_cycle_state(times)
    expected_derivative = hopf_on_cycle_derivative(times)
    expected_aux = hopf_on_cycle_aux(times)

    np.testing.assert_allclose(
        structured_to_array(trajectory, "x"),
        expected_state,
        atol=ADAPTIVE_ATOL,
        rtol=0.0,
    )
    np.testing.assert_allclose(
        structured_to_array(trajectory, "dx"),
        expected_derivative,
        atol=ADAPTIVE_ATOL,
        rtol=0.0,
    )
    np.testing.assert_allclose(
        structured_to_array(trajectory, "aux"),
        expected_aux,
        atol=ADAPTIVE_ATOL,
        rtol=0.0,
    )
