---
applyTo: "clode/kernels/**"
description: Use when editing OpenCL kernels under clode/kernels/. Read the numerical safeguards before changing kernel arithmetic.
---

# Kernel Numerics Rules

- Start with [numerical safeguards](../../.design/reference/numerics.md). Follow the [accepted step](../../.design/reference/numerics.md#follow-the-accepted-step) when changing stage times, reductions or controller behavior.
- For detector changes, check [event placement and order](../../.design/reference/observers.md#event-placement-and-order). For buffer changes, check [layout and readback](../../.design/reference/opencl.md).
- Keep shared wrappers small. Let each method or observer own the state and stage times it needs.
- Justify stricter tolerances in the target precision. Update the affected reference in the same PR when a numerical guarantee changes.
