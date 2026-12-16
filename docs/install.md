# Installation

**0.10.0 is unreleased.** These guides use the development API. `pip install clode` installs the 0.9.0 release from PyPI instead. If you are upgrading, read the [migration notes](https://github.com/patrickfletcher/clODE/blob/main/CHANGELOG.md) first.

## Install from a source checkout

Use Python 3.12 for a new environment. The current package requires Python 3.10 or newer.
From the root of the [clODE checkout](https://github.com/patrickfletcher/clODE), create and activate an environment:

```bash
python -m venv .venv
source .venv/bin/activate
```

On Windows, use `.\.venv\Scripts\Activate.ps1` in PowerShell instead of `source .venv/bin/activate`.
Then install the package:

```bash
python -m pip install .
python -m pip check
```

## Choose an OpenCL runtime

The clODE wheel contains the OpenCL kernel sources. PyOpenCL compiles them for the selected device at runtime, so installing the Python package alone does not provide a device.

- **GPU:** install your vendor's OpenCL-capable driver on Linux or Windows. On macOS, check which devices the system OpenCL runtime exposes.
- **CPU:** the Linux test suite runs on Ubuntu 24.04 with PoCL 5.0. On that distribution, install it with `sudo apt install pocl-opencl-icd`. Other distributions can supply different versions. On other platforms, use an OpenCL implementation that supports your CPU and operating system.

**PoCL 7.2 CPU warning:** with `pocl-binary-distribution==7.2` on Linux x86-64, some adaptive ensemble members reported completion at the wrong time, and some summary means were twice the expected value. Prefer PoCL 5.0 or another validated runtime. If several devices are available, [select the intended device](init_runtime.md) explicitly. clODE warns when the selected PoCL CPU reports driver version `7.2`; it does not change compiler settings.

## Verifying the installation

Run this outside the checkout to verify the installed package and list visible devices:

```bash
python -I -c "import clode; print(clode.__version__); clode.print_opencl()"
```

Check that the expected CPU or GPU appears before running the [first simulation](getting_started.md).
Use the platform and device IDs reported by clODE; their order can differ from `clinfo -l`.

## Checking a PoCL 7.2 CPU

The affected tests passed with `POCL_FORCE_PARALLEL_OUTER_LOOP=0` and fresh compilation. To reproduce that check from a checkout with the [test dependencies](https://github.com/patrickfletcher/clODE/blob/main/CONTRIBUTING.md) installed, substitute the PoCL platform and device IDs from the verification step above:

```bash
CLODE_TEST_PLATFORM_ID=0 CLODE_TEST_DEVICE_ID=0 \
POCL_FORCE_PARALLEL_OUTER_LOOP=0 POCL_KERNEL_CACHE=0 PYOPENCL_NO_CACHE=1 \
python -m pytest -q test/core_numerics/test_transient.py test/core_numerics/test_features_summary.py
```

This is a diagnostic, not a guarantee for other models. Verify representative ensemble members against individual solves and check their attained times before relying on results.
