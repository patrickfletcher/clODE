import numpy as np
import pytest

cl = pytest.importorskip("pyopencl")

import clode
from test.core_numerics.helpers import make_trajectory_simulator
from test.core_numerics.reference import (
    stable_linear_aux,
    stable_linear_derivative,
    stable_linear_state,
)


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


@pytest.mark.parametrize("model", ["stable_linear", "stable_linear_aux"])
def test_readback_skips_unwritten_trajectory_samples(model):
    capacity = 128
    simulator = make_trajectory_simulator(
        model, stepper=clode.Stepper.dormand_prince, t_span=(0.0, 2.0),
        dt=0.1, dtmax=0.5, abstol=1e-7, reltol=1e-6, max_store=capacity,
        single_precision=True,
    )
    rates = [0.25, 4.0]
    simulator.set_ensemble(parameters={"a": rates})
    executor = simulator._integrator
    buffers = executor._ensure_trajectory_buffers()

    # Widening a signaling float32 NaN raises under strict NumPy settings.
    # Leave one in each unwritten slot, including the dummy no-aux buffer.
    for buf in (buffers.t, buffers.x, buffers.dx, buffers.aux):
        cl.enqueue_fill_buffer(
            executor._runtime.queue, buf, np.uint32(0x7F800001), 0, buf.size
        ).wait()
    simulator.trajectory(update_x0=False, fetch_results=False)
    with np.errstate(invalid="raise"):
        # A field can also be requested before get_n_stored().
        states = executor.get_x()
        traces = simulator.get_trajectory()

    counts = executor.get_n_stored()
    assert 1 < counts[0] < counts[1] < capacity
    assert len(states) == max(counts) * simulator.num_variables * len(rates)
    # A signaling NaN can be quieted without a warning on some platforms.
    assert np.isfinite(states).all()
    fields = {"x": stable_linear_state, "dx": stable_linear_derivative}
    if simulator.aux_names:
        fields["aux"] = stable_linear_aux
    else:
        assert executor.get_aux() == []

    for trace, count, rate in zip(traces, counts, rates):
        assert len(trace.t) == count
        assert trace.t[-1] == 2.0
        assert np.all(np.diff(trace.t) > 0)
        for field, reference in fields.items():
            np.testing.assert_allclose(
                trace.to_ndarray(field), reference(trace.t, a=rate), atol=1e-5, rtol=0
            )


def test_trajectory_field_validates_counts_before_transfer():
    simulator = make_trajectory_simulator(
        "stable_linear", stepper=clode.Stepper.rk4, t_span=(0.0, 0.25),
        dt=0.25, max_store=3,
    )
    simulator.trajectory(update_x0=False, fetch_results=False)
    executor = simulator._integrator
    buffers = executor._require_trajectory_buffers()
    for invalid in (0, 4):
        cl.enqueue_copy(
            executor._runtime.queue, buffers.n_stored, np.array([invalid], dtype=np.uint32)
        ).wait()
        with pytest.raises(RuntimeError, match="Invalid trajectory sample count"):
            executor.get_t()
