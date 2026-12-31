# Numerical Accuracy in Single Precision

clODE runs efficiently in single precision, and the live solver and observer paths already use compensated timekeeping and summary accumulation where they materially help long ensemble and feature-extraction workloads. This page is the deeper dive: it explains what those mitigation choices buy you, what they do not buy you, and when double precision or shorter windows are still the safer choice.

Float32 arithmetic still has several predictable limits that matter for long integrations and online feature extraction:

- time-weighted mean updates can stop responding to late small contributions
- elapsed-time differences can lose significance when both endpoints are large
- repeated time updates can drift or stall once $dt$ is small relative to the spacing between adjacent representable times
- event detectors and local-extremum estimates can overreact to chatter or coarse sampling unless the observer configuration matches the signal

The reproducible script `examples/single_precision_accuracy.py` exercises the same float32 update patterns used by the current kernels and observers.

## The Core Float32 Facts

IEEE-754 float32 has 24 bits of significand precision, so the unit roundoff is

$$
u = 2^{-24} \approx 5.96 \times 10^{-8}.
$$

Near a value with magnitude about $2^e$, the gap between adjacent float32 numbers is approximately

$$
\operatorname{ulp}(x) \approx 2^{e-23}.
$$

That matters in two places.

First, a recurrence such as

$$
m_n = m_{n-1} + (x_n - m_{n-1}) \frac{\Delta t_n}{T_n}
$$

eventually applies updates that are smaller than the local float32 spacing of $m_n$.

Second, direct time updates such as

$$
t_{n+1} = \operatorname{fl}(t_n + \Delta t)
$$

become unreliable once $\Delta t$ is small relative to $\operatorname{ulp}(t_n)$. The notation does not matter here: `ti += dt` and `ti = ti + dt` perform the same floating-point addition and rounding.

## Compensated Mean Accumulation

The summary observer accumulates

$$
I_n = \sum_{k=1}^{n} \Delta t_k x_k
$$

with Neumaier compensation and computes the mean once at the end as $I_n / T_n$. A useful comparison baseline is the naive incremental mean recurrence `runningMeanTime(...)`.

The example script compares those two formulas on two synthetic float32 workloads:

- a half-window step from $1.0$ to $1.0001$
- a long smooth oscillation, $1 + 10^{-4}\sin(t)$

With the default script parameters:

- the half-window step has exact mean $1.00005$
- `runningMeanTime` stays at exactly `1.0`, losing the late offset entirely
- the compensated integral path returns about `1.00005007`, keeping the error near $7 \times 10^{-8}$
- on the smooth oscillation, `runningMeanTime` drifts by about $7.1 \times 10^{-6}$ while the compensated integral path stays near $7.5 \times 10^{-8}$

This is the clearest current empirical justification for the Neumaier-style integral path used in `summary`.

Compensation removes rounding error in the sum. It does not change the quadrature rule: each accepted step is weighted by the value at its end, so the mean also has a first-order discretization error that shrinks only with the step size. Check a mean against a known integral or a finer step before comparing it across settings.

## Feature Windows and Elapsed-Time Origin

Compensating the numerator is only part of the mean problem. The denominator still needs a trustworthy elapsed time.

The example script adds a large-origin stress test for a compensated mean where the numerator is accumulated in relative time, but the denominator is formed either as:

- `ti - t_start` in float32
- a separately accumulated relative elapsed time

With `dt = 0.01` over a 100-unit feature window:

- at `t0 = 0`, both paths return about `1.0000205`
- at `t0 = 1e4`, the `ti - t_start` path already biases the mean to about `1.02405` because the elapsed time snaps to `97.65625` instead of about `100`
- at `t0 = 1e6`, the `ti - t_start` path collapses completely because the float32 absolute time no longer advances relative to `t_start`

In clODE, the affected observers track elapsed feature time from solver-owned accepted step sizes instead of reconstructing it as `ti - t_start` or `t_this - t_last` in float32. That keeps time-weighted means, periods, and durations much more stable when a solve window starts at a large absolute time.

What remains limited is absolute timestamp resolution itself. Stored event timestamps and other absolute-time outputs are still float32 values, so a large origin can still quantize them in `ulp(t)`-sized jumps even when elapsed-time statistics stay accurate. For autonomous workflows where absolute timestamps are only labels, starting near `t = 0` is still the simpler float32 setup.

## Time Accumulation: What Helps, What Does Not

The same example script compares three float32 time-update strategies:

- direct repeated addition
- Kahan-style compensated addition
- structured reconstruction, `t0 + step * dt`

### Zero-origin drift

Starting from `t0 = 0`, `dt = 0.01`, and 200,000 steps:

- direct repeated addition ends about `1.64` time units away from the float64 reference
- Kahan-style accumulation reaches the correct endpoint in this test
- `t0 + step * dt` also reaches the correct endpoint in this test

This shows that even when $dt$ is representable, naive float32 accumulation can drift badly over long runs.

### Large-origin stall

Starting from `t0 = 1e6`, `dt = 0.01`, and 10,000 steps:

- `ulp(t0)` is `0.0625`, which is already larger than `dt`
- direct repeated addition stalls on the first step and never advances
- Kahan-style and structured updates recover the final endpoint, but only by moving in `0.0625` jumps

Compensation and structured reconstruction improve endpoint accuracy, but they do not create representable times between adjacent float32 numbers. Once $dt < \operatorname{ulp}(t)$, exact per-step absolute-time resolution is unavailable in a single float32 time variable.

### Long zero-origin horizon

The same script also pushes the zero-origin case to 30,000,000 steps.

- direct repeated addition first produces a zero increment at about step `22918664` and finishes at `262144.0` instead of `300000.0`
- Kahan-style and structured updates both first show zero increments at about step `13107201`, but they still reach the correct endpoint in this test
- this means Kahan-style and structured time control drift much better than naive accumulation, but they still quantize into larger jumps once $dt$ falls below the local float32 spacing
- if the step counter itself is cast to float32, unit-step exactness is also lost beyond $2^{24} \approx 1.68 \times 10^7$

So `t = t0 + step * dt` is a bounded-error float32 strategy, not a complete fix for absolute-time representability.

The example keeps that structured fixed-step reconstruction as a comparison baseline because it is easy to inspect and it explains why direct repeated addition drifts. clODE uses one time-base story across steppers:

- fixed-step steppers keep a Kahan-style compensated solve-relative elapsed pair and reconstruct stage and endpoint times from `t0 + elapsed`
- adaptive steppers use the same Kahan-style compensated solve-relative elapsed pair, with accepted step sizes instead of one constant `dt`

When an [adaptive trial](continuation.md#adaptive-step-limits) uses the entire remaining duration, clODE evaluates its endpoint stages at the member's start time plus the requested duration. Adding a rounded remainder to the elapsed time can otherwise land one representable time above or below the target. The same endpoint is used for the final slope, auxiliary values and stored time. Only an accepted trial advances the solver.

That unified compensated bookkeeping materially improves endpoint and elapsed-time stability, but it still does not change the underlying float32 spacing of absolute timestamps.

**Check status even when the final time looks right.** The device subtracts the two window endpoints in the selected precision to obtain the requested duration. In float32, the window `(1.0, 1.1)` spans about 0.100000024. A step of `0.1` advances about 0.100000001. The absolute time rounds to the displayed end, yet the remaining duration is too small to advance it again. An adaptive solve with `dt=dtmax=0.1` can report `NO_PROGRESS` here. For an autonomous model, moving the origin to zero can help. Check the accepted steps before continuing.

## Checking adaptive results

clODE advances with the higher-order solution in the [Bogacki–Shampine 3(2)](https://doi.org/10.1016/0893-9659%2889%2990079-7) and [Dormand–Prince 5(4)](https://doi.org/10.1016/0771-050X%2880%2990013-3) pairs. The difference from the lower-order solution estimates the local error. Each component must satisfy

$$
|e_i| \le \max\bigl(\mathrm{abstol},\ \mathrm{reltol}\max(|x_i|,|x_i^{\mathrm{trial}}|)\bigr).
$$

The controller uses the largest ratio of error to this bound. For a positive ratio $r$, its unconstrained step multiplier is $0.8\,r^{-1/(p+1)}$, with $p=2$ for BS23 and $p=4$ for Dormand–Prince. Growth is capped at five, including when the estimate is zero. A successful retry does not increase the next proposal. [Step limits](continuation.md#adaptive-step-limits) still apply. Other implementations of the same pair can use different error scales and step controllers.

Use a finite positive `reltol` whose ratio with `abstol` is representable in the solver's precision. The controller divides each error by `abstol / reltol`. With `reltol=0`, or a ratio that overflows, that scale is infinite, every error becomes zero and the first step is accepted whatever its error, with status `COMPLETED`.

`COMPLETED` reports that the solver integrated the requested duration. The local error estimate can still underestimate the error in a step. Repeat representative solves with smaller `dt` and `dtmax`, and compare the states and event times you use.

For example, take $x'=-a x$ and a trial of width $h$. For BS23 the difference between the two estimates is $x (ah)^3 (1-ah)/48$. At $ah=1$ this vanishes in exact arithmetic. Both estimates give $x/3$, about 9.4% below the exact value $x/e$ for positive $x$. Tightening tolerances alone can miss this case even in double precision.

## How To Run The Demonstration

Run the example from a source checkout:

```bash
python examples/single_precision_accuracy.py
```

If `matplotlib` is available, the script also produces a summary figure.

## Observer Safeguards for Oscillatory Features

### Amplitude floor with `min_amp`

The floor applies to the observed peak-to-peak range of `event_var`, even
when the thresholds are normalized. In the synthetic sine example in
`examples/single_precision_accuracy.py`, the signal ranges from −0.0005 to
+0.0005. Its total range is 0.001.

| `min_amp` | Up events | Reason |
| ---: | ---: | --- |
| 0 | 20 | The normalized levels follow the tiny oscillation. |
| 0.002 | 0 | The range stays below the chosen floor. |

Choose the floor for your model and units. Once the range has reached the floor,
small ripples can still produce crossings. An early transient can open the gate
for the rest of the observation, so consider advancing past it before measuring.
See [how detection works](observers.md#how-detection-works) for warmup behavior.

### Schmitt-trigger-style hysteresis with separate up/down thresholds

In `normalized_schmitt_trigger`, `x_up_threshold` and `x_down_threshold` are fractions of the range of `event_var` measured during warmup.

On a coarse sine wave with a high-frequency ripple superimposed:

- a single threshold (`x_up = x_down = 0.5` in normalized coordinates) reports 100 up-events
- a clear hysteresis gap (`x_up = 0.65`, `x_down = 0.35`) returns the expected coarse-cycle count of 20 up-events

A hysteresis gap requires the signal to return to the lower boundary before
another up event can count. Only `normalized_schmitt_trigger` also supports
[optional slope gates](observers.md#how-detection-works).

## Threshold-Crossing Timestamp Alternatives

The example script compares three threshold-timestamp choices on a coarse smooth crossing:

- sampled crossing time
- inverse-linear interpolation between the two bracketing samples, which is the method used for stored Schmitt-trigger transitions
- cubic Hermite interpolation using the same endpoint values and endpoint slopes

On an upward threshold crossing of a coarsely sampled sine wave:

- the sampled timestamp has mean error about `9.61e-2`
- inverse-linear interpolation reduces that to about `1.97e-3`
- slope-aware Hermite interpolation reduces it further to about `1.33e-6`

These results show why inverse-linear interpolation is a practical choice for stored threshold transitions. When the corresponding `dx` threshold is zero, the slope gate is ignored; when it is nonzero, the stored transition time is the later active boundary between the `x` and `dx` gates. They also show that slope-aware Hermite interpolation can be more accurate on smooth monotone crossings.

That caveat is real rather than theoretical. On ripple-heavy traces, one coarse timestep can contain multiple threshold crossings, which makes any single-crossing interpolation model ambiguous. In those cases, smaller `dt` or double precision is the safer choice.

## Locating peaks and troughs

The sign of the **slope** brackets a turn. The largest or smallest of three **values** can lie outside that bracket. For example, let `u = t - 5` and `x = 3u/16 - u³`.

| Time | 4 | 5 | 6 |
| --- | ---: | ---: | ---: |
| Value | 0.8125 | 0 | −0.8125 |
| Slope | −2.8125 | +0.1875 | −2.8125 |

The samples decrease throughout, yet the curve has a trough at 4.75 and a peak at **5.25**. Reporting the largest sample at 4 would place the peak before the positive slope at 5. This can also put a peak on the wrong side of a trigger.

`local_max` and the extrema used for derived features share these rules.

1. Require a slope reversal. For one zero between opposite signs, take that sample exactly. A zero alone does not establish a turn.
2. For opposite endpoint slopes, use a quadratic through three values at their actual time spacings when its vertex has the correct curvature, lies in the most recent step and is at least as extreme as both endpoints.
3. On the first step or if the quadratic fails those checks, fit a cubic Hermite curve to the two endpoint values and slopes. Use its stationary point inside the step. If no usable fit remains, keep the more extreme of those two endpoints.

For a retained extremum, the other state and auxiliary coordinates use the same time fraction, with a quadratic through their three values or linear interpolation when needed. They are estimates, even if the event time is exact. Threshold and neighborhood records use linear interpolation along the accepted segment.

The `single_precision_accuracy.py` sine example isolates the three-sample quadratic. Its mean peak-time error falls from about `5.15e-2` for the sample maximum to `3.57e-4` for the fitted vertex. It does not benchmark the full detector or guarantee accuracy for a particular model.

**Check resolution before interpreting a change in spike count.** Halve `dt` for fixed steps or reduce `dtmax` and tighten tolerances for adaptive steps. Compare event times, counts and the signal range, then repeat in double precision where available. A tiny range can normalize roundoff into apparent oscillations. A smaller step can resolve missed structure, while extra precision alone cannot separate multiple turns hidden in one step. See the [observer guide](observers.md#how-detection-works) for equality and plateau behavior.

## Neighborhood-Return Exit Times

For a [neighborhood return](observers.md#how-neighborhood-returns-are-timed), clODE joins the last sample inside the ball to the next sample on or outside its boundary. It estimates the exit time where this straight segment in normalized state space intersects the boundary.

Only the exit is interpolated. The center (`x0`) is a sampled state, so changing the step size can shift the center as well as the exit times. Compare the center, event count and intervals as you refine the step. If a whole visit falls between samples, interpolation cannot recover it.

## User Recommendations

- The compensated integral helper used by `summary` has a clear empirical justification.
- For autonomous feature extraction, the observers keep elapsed-time bookkeeping separate from large absolute timestamps, so means, periods, and durations are much more robust at large origins. If you also need high-fidelity absolute event timestamps, starting near `t = 0` is still the simpler float32 setup.
- For non-autonomous systems where absolute time matters semantically, prefer double precision or shorter windows when the timestamp itself must be resolved more finely than `ulp(t)`.
- The stepper time-base issue is a representability problem, not a notation problem.
- clODE uses the same compensated solve-relative elapsed bookkeeping across fixed-step and adaptive steppers rather than a one-float absolute-time update path. Double precision or shorter windows are still the safer choice when absolute-time fidelity itself is the requirement.
- The example script compares structured `t0 + step * dt` against Kahan-style updates because that fixed-step reconstruction remains a useful reference baseline alongside the live compensated elapsed-time path.
- Use `threshold_crossing` for a fixed level in model units or `normalized_threshold_crossing` for a fraction of each member's warmup range. Use `schmitt_trigger` or `normalized_schmitt_trigger` for hysteresis.
- Use a real hysteresis gap (`x_up_threshold > x_down_threshold`) when crossings chatter.
- Schmitt-trigger families store threshold-transition times with inverse-linear interpolation; the example script also compares that choice with Hermite interpolation on smooth monotone crossings.
- `normalized_neighborhood_return` keeps sampled anchors and stores exit times from the normalized ball with full-state linear segment interpolation.
- Set `min_amp` in the units of `event_var`. Check the range of `feature_var` separately if you use two channels.
- Validate event-sensitive settings on one representative trajectory before launching a large ensemble sweep.

For the runnable script inventory, see [examples.md](examples.md). For throughput-oriented timing notes, see [performance_notes.md](performance_notes.md).
