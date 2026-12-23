"""Recover each adaptive method's tableau from a compiled OpenCL step."""

from __future__ import annotations

import numpy as np
import pyopencl as cl
import pytest

from clode._opencl import OpenCLRuntime
from clode.runtime import _clode_root_dir
from test.core_numerics.helpers import TEST_DEVICE_ID, TEST_PLATFORM_ID


# Each row gives the stage time fraction followed by the weights of earlier
# slopes. The final two rows are the propagated and embedded formulas.
# Heun-Euler and Cash-Karp are internal headers, outside the public registry.
TABLEAUX = {
    "he12": (
        1,
        [(1, 1)],
        [1/2, 1/2],
        [1, 0],
    ),
    # Bogacki & Shampine (1989), doi:10.1016/0893-9659(89)90079-7
    "bs23": (
        2,
        [(1/2, 1/2), (3/4, 0, 3/4)],
        [2/9, 1/3, 4/9],
        [7/24, 1/4, 1/3, 1/8],
    ),
    # Dormand & Prince (1980), doi:10.1016/0771-050X(80)90013-3
    "dp45": (
        4,
        [
            (1/5, 1/5),
            (3/10, 3/40, 9/40),
            (4/5, 44/45, -56/15, 32/9),
            (8/9, 19372/6561, -25360/2187, 64448/6561, -212/729),
            (1, 9017/3168, -355/33, 46732/5247, 49/176, -5103/18656),
        ],
        [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84],
        [5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40],
    ),
    # Cash & Karp (1990), doi:10.1145/79505.79507
    "rkck": (
        4,
        [
            (1/5, 1/5),
            (3/10, 3/40, 9/40),
            (3/5, 3/10, -9/10, 6/5),
            (1, -11/54, 5/2, -70/27, 35/27),
            (7/8, 1631/55296, 175/512, 575/13824, 44275/110592, 253/4096),
        ],
        [37/378, 0, 250/621, 125/594, 0, 512/1771],
        [2825/27648, 0, 18575/48384, 13525/55296, 277/14336, 1/4],
    ),
}


# Return a different unit vector for each RHS call. Starting from zero, each
# stage state divided by h then exposes one row of coefficients directly.
SOURCE = """
#include "clODE_utilities.cl"
#include "clODE_random.cl"

void getRHS(const realtype t, const realtype x[], const realtype p[],
            realtype dx[], realtype aux[], const realtype w[]) {
    int stage = (int)aux[0]++;
    if (stage < N_VAR) {
        int offset = 1 + stage * (N_VAR + 1);
        aux[offset] = t;
        for (int j = 0; j < N_VAR; ++j)
            aux[offset + 1 + j] = x[j];
    }
    for (int j = 0; j < N_VAR; ++j)
        dx[j] = j == stage ? ONE : ZERO;
}

#include "steppers/adaptive_METHOD.clh"
#include "steppers/adaptive_explicit_step.clh"

__kernel void recover_tableau(__global realtype *out) {
    realtype x[N_VAR] = {ZERO}, slope[N_VAR], err[N_VAR];
    realtype p[1] = {ZERO}, w[1] = {ZERO};
    realtype aux[1 + N_VAR * (N_VAR + 1)] = {ZERO};
    const realtype h = RCONST(0.5);
    getRHS(ZERO, x, p, slope, aux, w);
    do_step(-ONE, ONE, ZERO, h, x, slope, p, h, aux, err, w);
    const int size = N_VAR * (N_VAR + 1);
    for (int j = 0; j < size; ++j)
        out[j] = aux[1 + j] / h;
    for (int j = 0; j < N_VAR; ++j) {
        out[size + j] = x[j] / h;
        out[size + N_VAR + j] = err[j] / h;
        out[size + 2 * N_VAR + j] = slope[j];
    }
    out[size + 3 * N_VAR] = aux[0];
    out[size + 3 * N_VAR + 1] = EXPON;
}
"""


@pytest.mark.parametrize("method", TABLEAUX)
@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_stepper_tableau(method, dtype):
    order, rows, high, low = TABLEAUX[method]
    n = len(high) + 1  # include the endpoint derivative for the next step
    runtime = OpenCLRuntime.create(
        platform_id=TEST_PLATFORM_ID or 0, device_id=TEST_DEVICE_ID or 0,
    )
    precision = "SINGLE" if dtype is np.float32 else "DOUBLE"
    program = cl.Program(runtime.context, SOURCE.replace("METHOD", method)).build(
        options=[f"-DCLODE_{precision}_PRECISION", f"-DN_VAR={n}", f"-I{_clode_root_dir}"]
    )
    size = n * (n + 1)
    out = np.empty(size + 3 * n + 2, dtype=dtype)
    buffer = cl.Buffer(runtime.context, cl.mem_flags.WRITE_ONLY, out.nbytes)
    program.recover_tableau(runtime.queue, (1,), None, buffer)
    cl.enqueue_copy(runtime.queue, out, buffer).wait()

    expected = np.zeros((n, n + 1))
    for stage, row in enumerate(rows, start=1):
        expected[stage, :len(row)] = row
    expected[-1, :n] = [1, *high]
    state, error, slope = out[size:-2].reshape(3, n)
    embedded = np.pad(low, (0, n - len(low)))
    tol = 4 * float(np.finfo(dtype).eps)
    assert out[-2] == n
    assert out[-1] == pytest.approx(1 / (order + 1), abs=tol)
    np.testing.assert_allclose(out[:size].reshape(n, n + 1), expected, atol=tol, rtol=tol)
    np.testing.assert_allclose(state, [*high, 0], atol=tol, rtol=tol)
    np.testing.assert_allclose(error, np.r_[high, 0] - embedded, atol=tol, rtol=tol)
    np.testing.assert_array_equal(slope, np.eye(n)[-1])
