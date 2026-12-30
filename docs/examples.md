<div id="examples"></div>

# Example scripts

Start with the [first ensemble](getting_started.md) if you have only the installed package. To run the [scripts](https://github.com/patrickfletcher/clODE/tree/main/examples) from a checkout, install the plotting dependencies with `python -m pip install ".[docs]"`. Then try `python examples/van_der_pol_periods.py`.

<div id="core-simulation-workflows"></div>

## What changes across the ensemble?

- The [Van der Pol script](https://github.com/patrickfletcher/clODE/blob/main/examples/van_der_pol_periods.py) compares four values of `mu` after a transient. Check how the mean period changes.
- [Spike counting](https://github.com/patrickfletcher/clODE/blob/main/examples/spike_counting.py) maps voltage peaks on a square grid. The [worked example](spike_counting.md) shows how to preserve rectangular grids and exclude incomplete measurements.
- [Exponential decay](https://github.com/patrickfletcher/clODE/blob/main/examples/find_steady_states.py) follows six initial values with different time constants. All approach the same target of 5.
- The [Ornstein–Uhlenbeck simulation](https://github.com/patrickfletcher/clODE/blob/main/examples/Ornstein_Uhlenbeck.py) repeats one noisy problem. Compare the ensemble mean and variance with the [stationary distribution](Ornstein-Uhlenbeck_process.md).

<div id="feature-extraction-and-event-observers"></div>

## Which events count?

Compare the marked events with the [observer rules](observers.md).

- Follow a [single threshold](https://github.com/patrickfletcher/clODE/blob/main/examples/visualize_events_threshold_crossing.py) or [two switching levels](https://github.com/patrickfletcher/clODE/blob/main/examples/visualize_events_schmitt_trigger.py). These two scripts and the [neighborhood diagram](https://github.com/patrickfletcher/clODE/blob/main/examples/visualize_events_neighborhood_return.py) draw the rule with NumPy and do not call clODE, so they cannot show what the detectors report. Check up and down times on a [voltage trace](https://github.com/patrickfletcher/clODE/blob/main/examples/visualize_events_threshold2.py).
- Locate [peaks and troughs](https://github.com/patrickfletcher/clODE/blob/main/examples/visualize_events_localmax.py) and check the slope at each one.
- Inspect the [neighborhood boundary](https://github.com/patrickfletcher/clODE/blob/main/examples/visualize_events_neighborhood_return.py), then find the [exits in state space](https://github.com/patrickfletcher/clODE/blob/main/examples/visualize_events_nhood2.py).

<div id="numerical-accuracy-and-performance-evidence"></div>
<div id="runtime-and-device-inspection"></div>

## Can I reproduce the result?

- Compare [two successive solves](https://github.com/patrickfletcher/clODE/blob/main/examples/continuation.py) with one long run. Read the [sampling rules](continuation.md#trajectory-windows) before changing the output stride.
- [Single precision](https://github.com/patrickfletcher/clODE/blob/main/examples/single_precision_accuracy.py) uses NumPy to isolate [rounding effects](numerical_accuracy.md) on means, timestamps and peak estimates.
- [List OpenCL devices](https://github.com/patrickfletcher/clODE/blob/main/examples/dump_opencl_info.py) before [timing the Lorenz system](https://github.com/patrickfletcher/clODE/blob/main/examples/dump_device_performance.py). This benchmark measures transient solves without trajectory storage. See [performance notes](performance_notes.md).
