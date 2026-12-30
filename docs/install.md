# Installation

These guides use **clODE 0.10**. If you are upgrading from 0.8 or 0.9, keep your original environment and review the [migration notes](https://github.com/patrickfletcher/clODE/blob/main/CHANGELOG.md#migrating-from-08-or-09) before changing an existing analysis.

## Create an environment

Use Python 3.12 for a new environment. The package requires Python 3.11 or newer.

```bash
python -m venv .venv
source .venv/bin/activate
```

On Windows, use `.\.venv\Scripts\Activate.ps1` in PowerShell instead of `source .venv/bin/activate`.

## Install from PyPI

Install the latest compatible [0.10 release](https://pypi.org/project/clode/) in the active environment.

```bash
python -m pip install "clode~=0.10.0"
python -m pip check
```

## Install from a source checkout

From the root of the [clODE checkout](https://github.com/patrickfletcher/clODE), use the active environment to install the checked-out version.

```bash
python -m pip install .
python -m pip check
```

## Choose an OpenCL runtime

The clODE wheel contains the OpenCL kernel sources. PyOpenCL compiles them for the selected device at runtime, so installing the Python package alone does not provide a device.

- **GPU:** install your vendor's OpenCL-capable driver on Linux or Windows. On macOS, check which devices the system OpenCL runtime exposes.
- **CPU:** the Linux test suite runs on Ubuntu 24.04 with PoCL 5.0. On that distribution, install it with `sudo apt install pocl-opencl-icd`. Other distributions can supply different versions. On other platforms, use an OpenCL implementation that supports your CPU and operating system.

### Known runtime issues

- **PoCL 7.2 on Linux x86-64.** With `pocl-binary-distribution==7.2`, earlier adaptive kernels sometimes reported `COMPLETED` too early, undercounted events or returned incorrect means. The revised stepper passed the previously failing checks on the same CPU. A separate integer-only OpenCL test still produced incorrect loop counts for independent work items. clODE retains its advisory warning for this CPU runtime. Prefer PoCL 5.0 or another validated runtime. See [Checking a PoCL 7.2 CPU](#checking-a-pocl-72-cpu).
- **Intel CPU on Windows.** On driver `2022.13.3.0.16_160000`, some larger normalized Schmitt ensembles terminated the Python process during observer initialization or feature extraction. An absolute threshold-crossing ensemble of a few hundred members did the same. This also happened with event retention disabled, and retaining thousands of events in double precision overflowed the stack. The cause remains open. Small runs can succeed on the same device. Use another validated device for these ensembles.

You can [select a device explicitly](init_runtime.md). clODE leaves work-group sizing to the OpenCL runtime and uses the same compiler options across drivers.

Some observer declarations still contain zero-length arrays when a model has no auxiliary variables. OpenCL compilers can warn about these declarations. The Intel crash above also occurred with a model that had an auxiliary variable and no zero-length arrays.

## Verifying the installation

Run this outside the checkout to verify the installed package and list visible devices:

```bash
python -I -c "import clode; print(clode.__version__); clode.print_opencl()"
```

Check that the expected CPU or GPU appears before running the [first simulation](getting_started.md).
Use [the device IDs reported by clODE](querying_opencl.md#ordering-note).

To check driver versions, run the following in Python.

```python
import pyopencl as cl

for platform in cl.get_platforms():
    for device in platform.get_devices():
        print(platform.name, device.name, device.driver_version)
```

## Checking a PoCL 7.2 CPU

To check your installation from a checkout with the [test dependencies](https://github.com/patrickfletcher/clODE/blob/main/CONTRIBUTING.md) installed, substitute the PoCL platform and device IDs from the verification step above.

```bash
CLODE_TEST_PLATFORM_ID=0 CLODE_TEST_DEVICE_ID=0 \
POCL_KERNEL_CACHE=0 PYOPENCL_NO_CACHE=1 \
python -m pytest -q test/core_numerics/test_transient.py \
    test/core_numerics/test_features_summary.py test/core_numerics/test_trajectory.py
```

If a case fails, repeat it with `POCL_FORCE_PARALLEL_OUTER_LOOP=0` for that command and both caches still disabled. A change in results helps isolate a compiler issue. This is a diagnostic only. clODE does not set that variable.

For your own model, compare representative ensemble members with individual solves. Check attained times, event counts and means even when the status is `COMPLETED`.
