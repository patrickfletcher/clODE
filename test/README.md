# Test Suite Layout

The supported local and CI bundles are defined in `tools/run_test_bundle.py`.
The files are not being physically moved into a final long-term directory layout yet, because the package structure is still in transition. Instead, the current suite is organized by domain through named bundles and pytest markers.

## Current domain taxonomy

- `smoke`: driver-independent packaging and frontend smoke checks.
- `frontend`: user-facing conversion and frontend integration tests.
- `runtime_api`: public runtime and simulator contract tests.
- `numerics`: exact-solution and fixed-expectation numerical regressions, including `test/core_numerics/`.
- `kernel_components` covers helper kernels and observer contracts.
- `opencl_internal` covers internal OpenCL support layers.

## Release gating

- `smoke` runs against installed wheels on Linux, macOS, and Windows. CI checks Python 3.11, 3.12 and 3.15 across platforms plus 3.13 and 3.14 on Linux.
- `release` is the OpenCL-backed release gate and currently combines `frontend`, `runtime_api`, and `numerics`.
- `opencl` is kept as a compatibility alias for `release`.
- CI and the release workflow run [the same wheel checks](../.github/actions/test-wheel/action.yml) on Linux with PoCL 5.0. The tests run from a temporary directory containing the test suite and tools so the source tree cannot shadow the installed package. Use the checkout matching the wheel for these tests. The sdist omits nested test suites.
- `extended` adds OpenCL internals, kernel components and supplemental numerical checks. The [compiled Runge–Kutta tableaux](kernel_components/test_stepper_tableaux.py), trajectory storage guards and two exact observer ordering tests also run in `release`.

## Running by bundle

- `python tools/run_test_bundle.py smoke`
- `python tools/run_test_bundle.py frontend`
- `python tools/run_test_bundle.py runtime_api`
- `python tools/run_test_bundle.py numerics`
- `python tools/run_test_bundle.py release`
- `python tools/run_test_bundle.py opencl_internal`
- `python tools/run_test_bundle.py extended`

## Running by marker

- `pytest -m release_gate` selects the same cases as `python tools/run_test_bundle.py release`.
- `pytest -m numerics` includes supplemental cases as well as the numerical release checks.
- `pytest -m runtime_api` selects runtime and API contracts.

Use `--collect-only -q` to inspect the selection without running the tests.

## Retired items

- `test/test_solver.py` was removed because it only contained skipped placeholder tests.
- `test/test_observers.py` was removed because it was a debug-only skipped script rather than an asserted regression suite.
- `test/test_clODE_utilities.py` was removed because it was a note file, not an executable test module.
- `test/test_trajectory.py` was removed because it was empty.
- `test/test_vdp_long.py` was removed because it was not part of the useful release or regression surface.
