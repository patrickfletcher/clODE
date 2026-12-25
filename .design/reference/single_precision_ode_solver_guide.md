# Reviewing floating-point changes

Start with the quantity that matters to the user. A change can leave the final state almost unchanged while moving a crossing or changing a classification. Consult the [clODE time and accumulation rules](single_precision_numerics_note.md) before altering solver or observer arithmetic.

## Before changing a kernel

1. Find the smallest input where the current and proposed expressions should differ. Include realistic units, a large or small scale, a boundary and a case with a known answer. Separate model conditioning, discretization error and rounding.
2. Compare the same input in the requested precision with an independent reference. Refine the step or tolerance. Track attained time, work, failures and the scientific output as well as state error.
3. Test the compiled path. Record device, driver, options and precision. Confirm the change in a public workflow. Recheck memory, execution time and reproducibility before adopting a costlier representation.

## What to look for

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

Mixed precision is an option to measure. Consider sensitive controller operations, reductions or residuals first. Check device support, throughput, registers and memory before widening whole state vectors. Compare strict arithmetic with any proposed compiler change. Reassociation can invalidate compensation, and fused operations can change threshold ties. Test finite-value handling on the actual build.
