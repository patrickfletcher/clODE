# Time and accumulation in clODE

Use the [floating-point review](single_precision_ode_solver_guide.md) for general numerical changes. These are the implementation constraints most likely to cause a silent regression here.

## Preserve two different conventions

In [kernel utilities](../../clode/kernels/clODE_utilities.cl), the two correction terms have different meanings.

| Quantity | Update and readback | Regression risk |
| --- | --- | --- |
| Monotonically increasing elapsed time | `compensatedTimeAdd` and `compensatedTimeValue` use a Kahan-style correction. Subtract the stored correction on readback. | Repeated addition to a large absolute time drifts or stops advancing. |
| General sums and weighted integrals | `compensatedSumAdd` and `compensatedIntegrateConstant` accumulate the missing contribution. Add it back to the sum. | A mean can lose small updates long before the last step. |

## Follow the accepted step

- Both fixed and adaptive methods keep elapsed time relative to each member's origin. Build fractional stage times from the compensated pair and origin. Adding a fraction to an already rounded absolute timestamp can erase it.
- Keep the derivative used as the next first stage aligned with the accepted endpoint. A rejected trial must leave the accepted state and statistics unchanged.
- Pass the **accepted width** directly to observers. Subtracting two rounded elapsed totals can lose it. The controller's next proposal can differ. See [adaptive time tests](../../test/core_numerics/test_adaptive_time.py).
- Persistent observers add the chunk's elapsed time to the offset at its start. Use elapsed coordinates for intervals and [event refinement](ode_event_interpolation_note.md), restoring absolute times for output. Separate event placement errors from timestamp quantization.
- Compensation does not improve the spacing of representable absolute timestamps. A large origin can still mask forcing phase or merge distinct event times. Preserve the [no-progress checks](continuation_timebase_note.md) and test negative and positive origins.

The [NumPy example](../../examples/single_precision_accuracy.py) illustrates arithmetic. Check actual compiled behavior with [kernel tests](../../test/kernel_components/test_kernel_math.py), then verify a public quantity such as a [time-weighted mean](../../test/core_numerics/test_features_summary.py).
