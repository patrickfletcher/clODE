---
applyTo: "clode/**"
description: Place clODE implementation changes and preserve supported calls.
---

# Package changes

- Follow [package ownership](../../.design/architecture.md#follow-a-problem-through-the-package). Keep model and measurement definitions in their Python packages, numerical work in the kernels and build, allocation, caching and dispatch in `clode._opencl`.
- Preserve [supported calls and flat imports](../../.design/architecture.md#compatibility) unless the task explicitly changes them. If the change would pick a default, call or result shape, check whether it is an [open decision](../../.design/decisions.md#open).
- For [state or cache changes](../../.design/architecture.md#state-and-invalidation), trace what happens on the [next solve](../../.design/reference/continuation.md).
