---
applyTo: "clode/**"
description: Use when editing clODE package source or kernels. Preserve the canonical package layout and compatibility strategy.
---

# Package Layout Rules

- Follow the [architecture](../../.design/architecture.md#follow-a-problem-through-the-package) when adding code. Keep definitions of scientific behavior in the relevant Python package and build, allocation, cache and dispatch logic in `clode._opencl`.
- Preserve [flat imports and supported calls](../../.design/architecture.md#compatibility) unless the task explicitly changes them. Update the relevant guidance when ownership or semantics change.
- Read the [numerical safeguards](../../.design/reference/numerics.md) before editing `clode/kernels/`. These kernels ship with the package. Check build keys, observer layouts and stepper definitions after changes.
