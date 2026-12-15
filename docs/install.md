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
- **CPU:** on Linux x86-64, `python -m pip install pocl-binary-distribution` provides a CPU runtime. On other platforms, use an OpenCL implementation that supports your CPU and operating system.

## Verifying the installation

Run this outside the checkout to verify the installed package and list visible devices:

```bash
python -I -c "import clode; print(clode.__version__); clode.print_opencl()"
```

Check that the expected CPU or GPU appears before running the [first simulation](getting_started.md).
Use the platform and device IDs reported by clODE; their order can differ from `clinfo -l`.
