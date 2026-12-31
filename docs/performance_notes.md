<div id="performance-notes"></div>

# Measure ensemble performance

Choose a scientific result first. For a period map, time the work to obtain **valid period estimates** at a stated accuracy. Count failures and cells with too few events separately. A transient benchmark answers a different question.

<div id="current-status"></div>

## Reproducible scripts in the repository

- [List devices](https://github.com/patrickfletcher/clODE/blob/main/examples/dump_opencl_info.py) before comparing runs.
- [Time a Lorenz ensemble](https://github.com/patrickfletcher/clODE/blob/main/examples/dump_device_performance.py) across devices using single-precision RK4. This measures transient solves.
- [Check numerical accuracy](numerical_accuracy.md) before interpreting a speed difference.

## What to report with a benchmark

| Record | Include |
| --- | --- |
| Environment | Script and revision, OS, Python, clODE, PyOpenCL, platform, device, driver and precision |
| Workload | Model size, ensemble shape, inputs, seed if applicable, transient, observation interval, stepper, step settings and tolerances |
| Output | Observer, event rule, retention, sampling stride, memory and data transferred |
| Result | Achieved error, completion and failure counts, number of usable measurements, repetitions, median time and spread |

<div id="what-is-still-missing"></div>

## Practical guidance

Measure initial compilation and setup separately from warmed runs. Include transfers and any host processing in end-to-end timing. Keep inputs and observation windows fixed. [Repeated calls](continuation.md) normally advance the experiment, which can change the cost and result.

Compare on-device summaries with a saved trajectory only when both measure the same quantity. Check identical detection and interpolation rules, particularly when the trace omits accepted steps. For event detectors, retained records include state and auxiliary coordinates, so memory grows with both model size and `max_event_timestamps`.
