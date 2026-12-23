from pathlib import Path
import sys

import numpy as np
import pytest

import clode
from test.core_numerics.helpers import device_kwargs_for_tests, structured_to_array


def test_vdp_converter_converts_vdp(tmp_path: Path) -> None:
    fixtures = Path(__file__).parent / "xpp"
    model = tmp_path / "van_der_pol_oscillator.xpp"
    model.write_text((fixtures / model.name).read_text())
    reference = fixtures / "van_der_pol_oscillator_reference.cl"
    generated = Path(clode.convert_xpp_file(str(model)))
    assert generated.read_text() == reference.read_text()

    # At mu=0 the solution is harmonic. Stop while y > 0 for the y**-1.5 output.
    simulator = clode.TrajectorySimulator(
        src_file=str(model),
        variables={"x": 1.0, "y": 1.0},
        parameters={"mu": 0.0},
        stepper=clode.Stepper.dormand_prince,
        t_span=(0.0, 0.25),
        dt=0.05,
        dtmax=0.1,
        max_steps=16,
        max_store=17,
        **device_kwargs_for_tests(),
    )
    assert simulator.aux_names == ["x2", "x3", "y4", "x5", "negx", "negy"]
    trajectory = simulator.trajectory()
    assert isinstance(trajectory, clode.TrajectoryOutput)
    assert simulator.get_status().item() == clode.SolverStatus.COMPLETED
    assert trajectory.t[-1] == 0.25

    x = np.cos(trajectory.t) + np.sin(trajectory.t)
    y = np.cos(trajectory.t) - np.sin(trajectory.t)
    np.testing.assert_allclose(
        structured_to_array(trajectory, "x"), np.column_stack((x, y)), atol=1e-6, rtol=0.0
    )
    expected_aux = np.column_stack((x**2, x**3, y**4, x**5, x**-2, y**-1.5))
    np.testing.assert_allclose(
        structured_to_array(trajectory, "aux"), expected_aux, atol=2e-6, rtol=0.0
    )


if __name__ == "__main__":
    sys.exit(pytest.main(sys.argv[1:]))
