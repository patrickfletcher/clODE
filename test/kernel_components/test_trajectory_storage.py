import numpy as np
import pytest

cl = pytest.importorskip("pyopencl")

import clode
from test.core_numerics.helpers import make_trajectory_simulator


@pytest.mark.parametrize("capacity, stride", [(1, 1), (3, 1), (2, 2)])
def test_trajectory_leaves_storage_beyond_capacity_untouched(capacity, stride):
    """A truncated host slice alone cannot reveal an excess device write."""
    simulator = make_trajectory_simulator(
        "stable_linear_aux", stepper=clode.Stepper.rk4, t_span=(0.0, 1.0),
        dt=0.25, max_steps=4, max_store=capacity, nout=stride,
    )
    members = 3
    simulator.set_repeat_ensemble(members)
    executor = simulator._integrator
    buffers = executor._ensure_trajectory_buffers()
    runtime = executor._runtime

    # Keep the uploaded capacity. Physically reserve every possible sample,
    # including time zero, so a regression only touches the guard region.
    sentinel = -12345.0
    arrays = {}
    for name, width in (("t", 1), ("x", 2), ("dx", 2), ("aux", 2)):
        host = np.full((5, members * width), sentinel, dtype=np.float32)
        assert getattr(buffers, name).size == host[:capacity].nbytes
        arrays[name] = host
        setattr(buffers, name, cl.Buffer(
            runtime.context, cl.mem_flags.WRITE_ONLY | cl.mem_flags.COPY_HOST_PTR, hostbuf=host
        ))

    simulator.trajectory(update_x0=False, fetch_results=False)
    assert executor._trajectory_buffers is buffers
    for name, host in arrays.items():
        cl.enqueue_copy(runtime.queue, host, getattr(buffers, name)).wait()
        assert np.all(host[:capacity] != sentinel), name
        assert np.all(host[capacity:] == sentinel), name
    assert executor.get_n_stored() == [capacity] * members
