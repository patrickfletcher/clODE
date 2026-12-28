---
applyTo: "clode/kernels/**"
description: Check OpenCL step, detector and memory changes in the shipped kernels.
---

# OpenCL kernels

- Start with [numerical safeguards](../../.design/reference/numerics.md). Follow the [accepted step](../../.design/reference/numerics.md#follow-the-accepted-step) when changing stage times, reductions or controller behavior.
- For detector changes, check [event placement and order](../../.design/reference/observers.md#event-placement-and-order). For buffer changes, check [layout and readback](../../.design/reference/opencl.md).
- Keep shared wrappers small. Let each method or observer own its state and stage times. Check affected build keys, observer layouts and stepper definitions.
- Justify stricter tolerances in the target precision. Update the affected reference when a numerical guarantee changes.
