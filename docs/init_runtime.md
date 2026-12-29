<div id="advanced-runtime-selection"></div>
<div id="automatic-selection"></div>

# Select an OpenCL device

Each simulator uses one device. With no selection arguments, clODE prefers a GPU, then an accelerator, then other devices, with PoCL CPU implementations as fallbacks. Check [which devices clODE sees](querying_opencl.md) and the [known runtime issues](install.md#known-runtime-issues) before comparing results.

<div id="inspecting-the-selected-runtime"></div>

## Select by platform and device index

Use the function and imports from [Getting Started](getting_started.md). Substitute the indices reported by `clode.print_opencl()` on your machine.

```python
problem = dict(
    rhs_equation=van_der_pol,
    variables={"x": 1.0, "y": 1.0},
    parameters={"mu": 1.0},
    t_span=(0.0, 200.0),
)
simulator = clode.FeatureSimulator(**problem, platform_id=0, device_id=0)
print(simulator.runtime_description)
print(simulator.platform_id, simulator.device_id)
```

To use the same device for another solve, pass its IDs to the new simulator. This selects the device. Each simulator has its own state.

```python
tracer = clode.TrajectorySimulator(
    **problem,
    platform_id=simulator.platform_id,
    device_id=simulator.device_id,
)
```

## Select by device type and vendor

For example, on a machine with an NVIDIA GPU, you can replace the index selection with a filter.

```python
simulator = clode.FeatureSimulator(
    **problem,
    device_type=clode.CLDeviceType.DEVICE_TYPE_GPU,
    vendor=clode.CLVendor.VENDOR_NVIDIA,
)
```

Omit the vendor to allow other vendors. See the [runtime API](api_reference.md#runtime-query) for selectors and device information.
