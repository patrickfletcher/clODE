# Numerical safeguards

Start with the quantity that matters to the user. A change can leave a final state almost unchanged while moving a crossing or changing a classification. Separate conditioning, discretization error and rounding. Check the compiled path at the requested precision and compare with an [independent reference](validation.md).

## Time and accumulation

The two correction terms in [kernel utilities](../../clode/kernels/clODE_utilities.cl) have different meanings.

| Quantity | Update and readback | Regression risk |
| --- | --- | --- |
| Monotonically increasing elapsed time | `compensatedTimeAdd` and `compensatedTimeValue` use a Kahan-style correction. Subtract the stored correction on readback. | Repeated addition to a large absolute time drifts or stops advancing. |
| General sums and weighted integrals | `compensatedSumAdd` and `compensatedIntegrateConstant` accumulate the missing contribution. Add it back to the sum. | A mean can lose small updates long before the last step. |

### Follow the accepted step

- Both fixed and adaptive methods keep elapsed time relative to each member's origin. Build fractional stage times from the compensated pair and origin. Adding a fraction to an already rounded absolute timestamp can erase it.
- Keep the derivative used as the next first stage aligned with the accepted endpoint. A rejected trial must leave the accepted state and statistics unchanged.
- Pass the **accepted width** directly to observers. Subtracting two rounded elapsed totals can lose it. The controller's next proposal can differ. See [adaptive time tests](../../test/core_numerics/test_adaptive_time.py).
- Persistent observers add the window's elapsed time to the offset at its start. Use elapsed coordinates for intervals and [event refinement](observers.md#event-placement-and-order), restoring absolute times for output. Separate event placement errors from timestamp quantization.
- Compensation does not improve the spacing of representable absolute timestamps. A large origin can still mask forcing phase or merge distinct event times. Preserve the [no-progress checks](../../docs/continuation.md#adaptive-step-limits) and test negative and positive origins.

The [NumPy example](../../examples/single_precision_accuracy.py) illustrates arithmetic. Check actual compiled behavior with [kernel tests](../../test/kernel_components/test_kernel_math.py), then verify a public quantity such as a [time-weighted mean](../../test/core_numerics/test_features_summary.py).

### Time means need a quadrature rule

Compensation fixes rounding in a sum. It doesn't choose the rule that the sum approximates. Every observer weights an accepted step by its end value, a first-order rule, and the [error is large for an adaptive run](../known-issues.md#time-means-use-the-end-of-each-step). In the decay test there, a trapezoid over the same steps was far closer, and a trapezoid corrected by the slope difference, `h²(dx_prev − dx)/12`, was within 0.001%. These are candidates, not a decision:

| Rule | Needs | Caution |
| --- | --- | --- |
| Trapezoid | The previous sample, which event observers already keep and `summary` doesn't | Second order only |
| Trapezoid with the slope correction | The previous sample and slope | Slopes of a stochastic model include noise. Use the plain trapezoid there, and for auxiliaries. |
| The mean as one more integrated state | One extra state under error control | It changes the accepted steps |

On equal steps over whole periods, endpoint rules can look very accurate, because endpoint errors partly cancel. Adaptive steps correlate with phase and remove that cancellation, so test means on a transient and with adaptive steps. A test against the mean of sampled endpoints can't detect the problem.

### Tolerances must be representable

Adaptive control divides every error by `abstol / reltol`. A zero, infinite or NaN `reltol`, or a ratio that overflows, makes the scale infinite and every error zero, and the first step is accepted ([known issue](../known-issues.md#adaptive-error-control-can-switch-off)). Check tolerances in the solver's precision, not only in Python: `1e-50` rounds to zero in single precision. Rebase times too, because a [far span](../known-issues.md#a-span-far-from-zero-loses-its-small-endpoint) loses its small endpoint in the duration before compensation can help.

### Stepper constants share the model's namespace

The stepper tableaux define unprefixed macros such as `A2`, `B21`, `C1` and `E1` that are visible to the right-hand side, and some are unparenthesized expressions. A model name that matches one is [silently replaced](../known-issues.md#model-names-clash-with-stepper-macros). Prefix or undefine them, and build each model under every stepper when changing them.

### Integer widths in addressing

Member offsets in `transient.cl`, `features.cl` and `initializeObserver.cl` use signed `int`, unlike the trajectory kernel, which uses `size_t`. See [addressing and limits](opencl.md#structs-and-execution-changes) for the boundary and the test to write.

## Reviewing floating-point changes

Find the smallest input where the proposed and current expressions should differ. Include realistic units, extreme scales, a boundary and a case with a known answer. Refine the step or tolerance. Track attained time, work, failures and the scientific output as well as state error.

| Symptom | Check | Response to evaluate |
| --- | --- | --- |
| An update disappears | Compare the increment with the local spacing of the stored value. Equality may also be a true equilibrium. | Change units, separate an origin and offset, or raise precision for the sensitive quantity. A smaller step can make rounding worse. |
| Subtraction loses the signal | Compare the result with the size and error of both operands. Inspect finite differences, residuals and near-zero slopes. | Reformulate. For small `x`, evaluate `sqrt(1+x) - 1` as `x / (sqrt(1+x) + 1)`. |
| A reduction drifts | Vary order, length and dynamic range. Test mixed signs. | Use compensated or pairwise sums. For variance, avoid subtracting two large nearly equal moments. |
| Intermediate values overflow or underflow | Inspect exponentials, products, norms, divisions by a small range and subnormal handling. | Rescale, reformulate or work in log space. Do not mask genuinely invalid states with an arbitrary floor. |
| A controller stalls | Check state scaling, error weights, the smallest representable step and accepted versus rejected work. | Locate the observed accuracy floor. A requested tolerance by itself establishes no accuracy guarantee. |
| An event moves or disappears | Check both sampled endpoints, equality, warmup range, near-flat turns and multiple crossings per step. | Refine the step before changing the detector. Bound interpolation to the bracket. |

Binary32 has 24 significant binary digits for normal values. Its spacing above 1 is `2^-23`. Converting a step count to binary32 loses consecutive integers beyond `2^24`. Widening an already rounded output cannot restore missing information.

## When assessing new methods

For stiff systems, separate stability limits from roundoff. Check Jacobians against independent derivatives, perturbation sizes and variable scales. Report scaled residuals, conditioning where practical and actual solution error. A small Newton update alone cannot prove convergence. Keep linear failures distinct from error-test rejections.

Mixed precision is an option to measure. Consider sensitive controller operations, reductions or residuals first. Check device support, throughput, registers and memory before widening whole state vectors. Compare strict arithmetic with any proposed compiler change. Reassociation can invalidate compensation, and fused operations can change threshold ties. Test finite-value handling on the actual build. Record device, driver, options and precision. Recheck memory, execution time and reproducibility in a public workflow.
