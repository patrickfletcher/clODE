# Known issues

- **Adding.** Include only bugs you can reproduce. Say what happens, what to do meanwhile and how to check a fix. Unconfirmed reports go in the [inbox](ideas.md#inbox).
- **Fixing.** Remove the entry in the same PR and add a test that fails without the fix. Add a changelog entry if results change.
- **Discussing or handing off.** Open a GitHub issue and link it from the entry.

Bugs and limits to check before choosing a fix or opening an issue. The [roadmap](roadmap.md#work-streams) says what is ready and which jobs to do together. Driver advice for users stays in the [installation guide](../docs/install.md#known-runtime-issues).

Unless an entry names another device or precision, it was reproduced with the 0.10.0 package code on an NVIDIA RTX A4000 laptop GPU and an Intel CPU OpenCL runtime. Other limits come from the code and user guides. A limit with no **Fix** bullet has no planned fix. This file holds the symptom, the evidence and the workaround. The design home in the table below holds the rule that a fix must keep and the plan for it.

## Index

| Area | Design home | Roadmap stream |
| --- | --- | --- |
| [Solver numerics](#solver-numerics) | [numerics reference](reference/numerics.md), [numerics plan](plans/numerics.md) | Numerical methods |
| [Observers and measurements](#observers-and-measurements) | [observers reference](reference/observers.md), [observer guide](../docs/observers.md) | Measurements |
| [Random numbers and noise paths](#random-numbers-and-noise-paths) | [random numbers plan](plans/random-numbers.md), [continuation](reference/continuation.md) | Random numbers and sampling |
| [Python runtime and settings](#python-runtime-and-settings) | [API plan](plans/api.md), [continuation](reference/continuation.md), [long runs plan](plans/long-runs.md) | API and defaults, Long and large runs |
| [Models and translation](#models-and-translation) | [models plan](plans/models.md) | Models and import |
| [Kernels, builds and devices](#kernels-builds-and-devices) | [OpenCL reference](reference/opencl.md), [kernels plan](plans/kernels.md) | Kernels and compilation |
| [Examples and tests](#examples-and-tests) | [validation reference](reference/validation.md) | Tests, docs and paper |

Entries that change numerical results when fixed need a changelog entry. Those marked *decision* also change a call or a result, so they wait for an [open decision](decisions.md#open).

## Solver numerics

### A blow-up can be reported as completed

- **What happens.** The exact solution of `x' = x²` from `x = 1` becomes infinite at `t = 1`. Over `[0, 2]`, Euler, Heun and RK4 return `inf` with status `COMPLETED`. Dormand–Prince stops near `t = 1` with `STEPPER_FAILED`. In a feature table such a run can have an infinite range and pass for active. After a transient it can look quiet instead. A NaN initial state on fixed steps also completes, with a NaN mean.
- **Cause.** The [adaptive wrapper](../clode/kernels/steppers/adaptive_explicit_step.clh) checks the candidate state, its end slope and the error estimate, not the stages in between. A derivative that is NaN only near `t = 0.2` was missed by Dormand–Prince, which completed with a finite final state. The [fixed-step wrapper](../clode/kernels/steppers/fixed_explicit_step.clh) has no check.
- **Until it's fixed.** Check final states with `np.isfinite` as well as `get_status()`. Bound steps around a known domain edge.
- **Fix.** Stop at the first nonfinite state and report `STEPPER_FAILED`. The [finite-check cost](plans/numerics.md#finite-checks-in-the-step-loop) was measured on one workload and differs a lot between devices. Stage checks cannot catch a singularity between samples, so say so in the guide.

### Adaptive error control can switch off

- **What happens.** With `x' = -10x`, `x(0) = 1` over `[0, 1]`, `dt = dtmax = 1`, `abstol = 1e-7` and `reltol = 0`, Bogacki–Shampine and Dormand–Prince accepted the first step and returned −125.67 and 1124.33 for an exact 4.5e-5, with status `COMPLETED`, in both precisions on both devices. An infinite `reltol` gave NaN with status `COMPLETED`. `abstol = 50` with `reltol = 1e-37` (single) or `1e-307` (double) accepted the same step.
- **Cause.** The [adaptive wrapper](../clode/kernels/steppers/adaptive_explicit_step.clh) divides every error by `abstol / reltol`. When that ratio is infinite the scaled error is zero.
- **Until it's fixed.** Use a finite positive `reltol` whose ratio with `abstol` is representable in the solver's precision.
- **Fix.** Check tolerances in the solver's precision when they are set: finite, nonnegative, and with a ratio the precision can represent. The example above must then raise. Absolute-only control is [parked](decisions.md#parked).

### Narrow excursions can be missed

- **What happens.** For `sin t > 0.95`, Dormand–Prince found 25 of 32 crossings at tolerance `1e-3` and 32 at `1e-6`. RK4 with `h = 1` found 20.
- **Until it's fixed.** Reduce `dtmax`, not only the tolerance.

### A span far from zero loses its small endpoint

- **What happens.** `t_span=(-2**24, 0.5)` in single precision, or `(-2**53, 0.5)` in double, returned `COMPLETED` at time 0.0 after one step of 16,777,216 (9.0e15 in double), although both endpoints are representable. The duration loses the small endpoint before compensation.
- **Until it's fixed.** Shift time so the span starts near zero.
- **Fix.** Carry the target as a high and a low part.

### Splitting a fixed-step run at decimal times overshoots

- **What happens.** With `dt = 0.1`, one RK4 solve of `[0, 1]` takes 10 steps. Ten calls of nominal length 0.1 ended at 1.4 in single precision and 1.3 in double, all `COMPLETED`, because each window's length is the difference of two rounded endpoints. Bogacki–Shampine ended at 1.0, but 4 of 10 windows in single precision and 1 of 10 in double reported `NO_PROGRESS`, where the rounded window had zero length.
- **Until it's fixed.** Choose windows that are whole multiples of `dt` in binary, such as 0.125, and check `get_final_time()`.
- **Fix.** The [long-run plan](plans/long-runs.md#decimal-windows) keeps a global target time and step count instead.

### Long single-precision windows blur extremes

- **What happens.** At elapsed time `1e5`, a period-1 signal had maximum 1.0078 and minimum 0.9990. Its mean, 1.00002, was accurate.
- **Until it's fixed.** Use means or double precision.

## Observers and measurements

### Time means use the end of each step

- **What happens.** Every observer weights each step by the value at its end, a first-order rule. For `x' = -x`, `x(0) = 1` over `[0, 10]` with Dormand–Prince in double precision, the mean of `x` was 30% low at `abstol = reltol = 1e-3` and 11% low at `1e-6`. The final state was accurate to 1.9e-5 and 5.5e-8. A trapezoid over the same steps was 4.9% and 0.49% high. A driven periodic pulse over ten periods was 6.4% high at `1e-3` and 0.6% at `1e-6`. With fixed RK4 steps of 0.1 the mean was 0.031 off, and the error fell at order 0.98 to 0.99. A [test](../test/core_numerics/test_features_summary.py) pins the rule and calls it "right endpoints".
- **Cause.** Each observer calls `compensatedIntegrateConstant` with the end-of-step value ([utilities](../clode/kernels/clODE_utilities.cl)). Compensation removes rounding error, not this error.
- **Until it's fixed.** Tightening the tolerance helps slowly. Reduce `dtmax` or the fixed step until the mean stops moving, and don't compare means across step sizes.
- **Fix.** Compare the [second-order rules](plans/numerics.md#time-means), then use one. Every mean changes. Check the decay above against `(1 − e^−T)/T` and require order 2 or better, which replaces the pinned test. Changelog.

### `local_max` follows the wrong variable with legacy settings

- **What happens.** For `a = sin t` (3 maxima) and `b = sin 5t` (16 maxima), `LocalMaximumConfig(event_var="b")` counted 16. The constructor keyword `event_var="b"`, `set_observer_parameters(event_var="b")` and switching from a threshold observer counted 3. `get_observer_configuration()` still reported `event_var='b'` and the output was labelled `b`.
- **Cause.** The [kernel](../clode/kernels/observers/observer_local_maximum.clh) detects turns with `fVarIx` and gates, stores and labels with `eVarIx`. Only the typed configuration sets both in [`_resolve_observer_params`](../clode/observers/types.py).
- **Until it's fixed.** Use `LocalMaximumConfig`.
- **Fix.** Use `eVarIx` throughout the kernel. All four routes above must count the same. Changelog.

### The absolute Schmitt range gate can lose an event

- **What happens.** For `x = cos 2πt`, levels ±0.3 and ten periods, `min_amp` up to 1.29 counted 10 events and 1.35 or more counted 9, with the first up moved from 0.80 to 1.80. A threshold observer with the same gate counted 10.
- **Cause.** The [gate](../clode/kernels/observers/observer_schmitt_trigger.clh) also blocks the down transition, so the detector stays up and misses the next up.
- **Until it's fixed.** Keep `min_amp` well below the signal range, or count with a threshold observer.
- **Fix.** Update the up and down state always and apply the gate only to recording. Changelog.

### An event goal works once

- **What happens.** With goal 3 and three windows of ten periods, the counts were 3, 13 and 23 and the statuses `TERMINAL_EVENT_REACHED`, then `COMPLETED` twice. The default goal is 100, so a 1,000-period run stopped at `t = 99.09`. `max_event_count=1.5` becomes 1.
- **Until it's fixed.** Set `max_event_count=0` when you split a run.
- **Fix.** *Decision:* [total or per call](decisions.md#event-goals-across-calls). The kernels stop on `eventcount == maxEventCount`. Use `>=` and test across calls.

### `transient()` between `features()` calls leaves stale event history

- **What happens.** For a period-1 signal, `features()` to 3.3, `transient()` to 10 and `features()` to 13.3 reported event times 3.38 to 6.38 where the exact crossings are 10.08 to 13.08, with a minimum period of 0.3. Adding `initialize_observer=True` gave correct times.
- **Cause.** The feature executor keeps the observer initialized through `transient()`, so the next call continues the old samples and ignores the skipped time.
- **Until it's fixed.** Pass `initialize_observer=True` after any `transient()`.
- **Not affected.** `summary` averages only the observed windows. For `x = t` over `[0, 1]` and `[3, 5]` it gave 2.834 against an exact 2.833.
- **Fix.** *Decision:* [raise for event detectors](decisions.md#observers-after-a-transient). Test the sequence above.

### Normalized calibration status is invisible

- **What happens.** Warmup that stops early or runs out of steps still sets the thresholds. `features()` reports only the measurement. A transient that alone ended `STEPPER_FAILED` was reported `TERMINAL_EVENT_REACHED` by a normalized run, and different warmup budgets gave different crossings with the same status.
- **Until it's fixed.** Run the identical transient first and check its status, or use absolute thresholds.
- **Fix.** *Decision:* [report it per member](decisions.md#clear-answers).

### Stochastic warmup replays state but not history

- **What happens.** Seeded Brownian paths, a normalized neighborhood observer set to ignore every event (`min_amp = 1e6`) and a four-step measurement should give the same amplitudes after a four-step or a five-step calibration. Final states matched the seeded trajectories, but 40 of 128 amplitudes differed.
- **Cause.** After warmup `initializeObserver.cl` evaluates the right-hand side with the last noise draw, and the neighborhood detector's initialization overwrites the first slope and auxiliary history.
- **Until it's fixed.** Use absolute thresholds with noisy models.
- **Fix.** Save and restore the initial draw, and test against trajectory slot zero. Changelog.

### Placeholder extremes are returned

- **What happens.** With no accepted step (`max_steps=0` or a zero-length span) the maxima and minima are ±3.4e38 (±1.8e308 in double) and the mean is 0. A NaN initial state on fixed steps gives the same extremes and a NaN mean.
- **Until it's fixed.** Check status and step count before reading extremes.
- **Fix.** Return NaN when no finite sample arrived.

### Observed minima and maxima omit the initial point and miss peaks between steps

- **What happens.** A decay from 1 with `h = 0.2` reported `max x = 0.819`, where the true maximum is 1. A fitted peak can exceed the reported maximum.
- **Until it's fixed.** Include the initial state yourself and refine the step.

### Event times are less accurate than the state

- **What happens.** At tolerance `1e-7` in double precision the final-state error was 4.5e-7, the crossing-time error 1.3e-3 and the peak-time error 7.3e-5.
- **Until it's fixed.** Refine `dtmax` before reading periods to the state's accuracy.
- **Fix.** A [better interpolation](ideas.md#numerical-methods) is open.

### Steady members look active to normalized detectors

- **What happens.** After a transient, all 200 steady members recorded events with every normalized detector (maximum counts 48 to 60). Adaptive-step jitter gave a range of about 3e-5. `local_max` recorded none.
- **Until it's fixed.** Set `min_amp` above the solver noise.

### Some turns and crossings are missed

- **What happens.** [Flat minima](../docs/observers.md#how-detection-works) and pairs of crossings inside one step go undetected.
- **Until it's fixed.** Refine the step.
- **Fix.** A rule for flat turns is an [open question](ideas.md#measurements).

### An all-zero secondary record looks like padding

- **What happens.** Primary counts can't show which minima or down transitions are valid. See [missing measurements](../docs/observers.md#missing-measurements).

### `min_imi` and `eps_dx` do nothing

- **What happens.** They are accepted only for compatibility.
- **Until it's fixed.** Use the settings of the chosen [observer](../docs/observers.md#observer-parameters).

## Random numbers and noise paths

### Different seeds share noise paths

- **What happens.** With 1,024 members, seeds 42 and 43 gave 1,023 identical paths, shifted by one member. The same seed gives different paths when the ensemble size changes. Neighboring members are also correlated early in a run: 0.33 after one step in one test and 0.37 with 128 members in another.
- **Cause.** [`_make_rng_state`](../clode/_opencl/executors.py) starts member `i` of `N` from `seed + i` and `seed + N + i`.
- **Until it's fixed.** Space seeds by at least the ensemble size. That avoids shared paths but leaves the early correlation. The [Ornstein–Uhlenbeck guide](../docs/Ornstein-Uhlenbeck_process.md) suggests comparing several seeds without this warning.
- **Fix.** [Hash the seed and member ID](plans/random-numbers.md#1-fix-seeding). Seeded results will change, so add a changelog entry.

### A seed is lost when the ensemble is resized

- **What happens.** `seed_rng(42)` followed by a change in ensemble size gives different noise on every run, with no warning.
- **Cause.** Resizing allocates new buffers. `set_problem_data` in the [executor](../clode/_opencl/executors.py) fills them from a new random seed because nothing kept the old one.
- **Until it's fixed.** Call `seed_rng()` after `set_ensemble()` or `set_repeat_ensemble()`.
- **Fix.** Remember the seed and apply it to the new buffers. Do this with the seeding fix above.

### Polar noise can draw NaN

- **What happens.** With seed 13835058055282163967 and one unit step, 131,072 members gave 256 nonfinite states in single precision and none in double.
- **Cause.** [`randn`](../clode/kernels/clODE_random.cl) accepts `w = 0` in `while (w >= ONE)` and then computes `log(0) / 0`.
- **Until it's fixed.** Check `np.isfinite`.
- **Fix.** Reject `w <= 0`. Keep a direct state test.

### Editing settings between noisy windows changes the noise path

- **What happens.** A seeded noisy model gives a different second window if you call `set_solver_parameters()` with no arguments, change `nout` or change only `max_steps` between the windows. In one test the second window ended at 0.043 instead of −0.465. `Simulator` and `FeatureSimulator` do this. `TrajectorySimulator` does not. The adaptive step proposal is reset too.
- **Cause.** `set_solver_settings` in the [transient executor](../clode/_opencl/executors.py) clears the prepared noise increments and cached solver state. The generator has already advanced, so the increment is lost.
- **Until it's fixed.** Set every solver setting before the first window, then call `seed_rng()`.
- **Fix.** Keep the prepared increments and proposal when the edit doesn't change them. A no-op edit must match the uninterrupted run in all three simulators.

## Python runtime and settings

### Invalid time and step settings are accepted

- **What happens.** `t_span=(1, 0)` and `(0, nan)` return `COMPLETED` after no steps. With RK4, `dt = 0` or a negative `dt` ends in `MAX_STEPS_REACHED`, the negative one with time running back to −0.75, and `dt = nan` completes with NaN.
- **Until it's fixed.** Check `t_span` and `dt`, and compare `get_final_time()` with the end.
- **Fix.** Reject nonfinite, decreasing or non-positive values after conversion to the solver's precision. Test the constructor and the setters. Do this with the [tolerance check](#adaptive-error-control-can-switch-off).

### Conflicting settings are ignored silently

- **What happens.** Passing `solver_parameters=SolverParams(dt=0.01)` with `max_steps=5` leaves `max_steps` at 1,000,000.
- **Cause.** `_resolve_solver_params` in the [settings module](../clode/simulation/params.py) returns the bundle and drops the keywords.
- **Until it's fixed.** Use one form or the other. Confirm with `get_solver_parameters()`.
- **Fix.** *Decision:* [warn](decisions.md#clear-answers). The keyword defaults must become `None` first, so the code can tell what was passed.

### Ensemble rules are loose

- **What happens.**
  - Changing the ensemble size drops an earlier sweep. After `k = [1, 2, 5]` on three members, passing five values of `x` alone set `k` to its default for all five. The docstring says so, but nothing warns you.
  - `set_repeat_ensemble(3)` on a three-row table leaves the rows alone. With any other size it uses the defaults, as documented.
  - Arrays shaped `(2, 3)` and `(3, 2)` pair by flat position.
  - `set_repeat_ensemble(0)` raised `INVALID_BUFFER_SIZE` and left size 0 on the host and 1 on the device. A rejected resize can leave the host shape and the buffers disagreeing.
- **Cause.** `_make_problem_data` in the [problem](../clode/problem/ivp.py) keeps the inputs you don't pass only when the size is unchanged or was one. It also stores the new size before the data is checked.
- **Until it's fixed.** Pass every varying input again when the size changes. Check `ensemble_shape`, `get_initial_state()` and the parameters.
- **Fix.** Apply an edit only after it validates. *Decision:* [what should raise](decisions.md#ensemble-sizes-and-shapes).

### Observer edits are not checked

- **What happens.** The constructor rejects an absolute level of −20 for a normalized threshold. `set_observer(normalized_threshold_crossing)` accepts it and counted 0 events with `COMPLETED`. The legacy path stores an out-of-range `event_var` index (5). A failed `set_summary_selection` keeps the rejected request.
- **Until it's fixed.** Use typed configurations and read back `get_observer_configuration()`.
- **Fix.** Validate in `set_observer` and apply an edit only after it passes.

### Two simulators can share one problem

- **What happens.** `Simulator(ivp=m)` keeps the object [without copying it](../clode/simulation/base.py). After one simulator's inputs changed, the other reported the new initial state and parameters although its device buffers still held the old ones (for `x' = k` the reported inputs implied 14, the run gave 1), and a later partial update on it carried the first's values in. Reading is enough: for `x' = 1` from 0, a second simulator built from `m` ended at 1.0, or at 2.0 if the first had run `transient()` and `get_initial_state()`. Getters such as `get_final_state()` can return internal arrays, so writing `-42` to one changed later reads. Sorting `variable_names` on a trace changed a later fetch.
- **Until it's fixed.** Give each simulator its own `InitialValueProblem`. Treat returned arrays and name lists as read-only.
- **Fix.** *Decision:* [copy both](decisions.md#clear-answers). Test two simulators and an edit through a returned array.

### Results pass through Python lists

- **What happens.** For 400,000 members and 20 features the solve took 0.55 s, the device copy 0.02 s and `get_observer_results()` 0.5 s.
- **Until it's fixed.** Fetch only when needed.
- **Fix.** The [executor getters](../clode/_opencl/executors.py) can return arrays instead.

### New parameters keep the last state and reset every clock

- **What happens.** A reused simulator starts the next batch where the last one ended. A member that stopped early [skips ahead](reference/continuation.md#what-continues) to the shared start time.
- **Until it's fixed.** Pass `variables` with `parameters` to start fresh. Check attained times before changing parameters partway through an experiment.
- **Fix.** *Decision.* Let a call [say where a run starts](decisions.md#where-a-new-ensemble-starts).

### Every new simulator recompiles

- **What happens.** Creating a second identical simulator took 1.7 s for the burst model, 1.5 s of it in the compiler. Each one has its own context and [program cache](../clode/_opencl/program_cache.py).
- **Until it's fixed.** Reuse one simulator and restate its initial state.
- **Fix.** [Sharing programs](plans/kernels.md#sharing-programs-between-simulators) needs a shared context or a reloaded binary.

### Step limits ignore the model's time unit

- **What happens.** `dtmax` is 0.5 and `max_steps` is 1,000,000 by default. A slow model in milliseconds can take far more steps than it needs, or stop early without a warning.
- **Until it's fixed.** Set `dtmax` for your model and check `get_status()`.
- **Fix.** *Decision:* [better step limits](decisions.md#default-limits).

### Trajectories reserve 1,000,000 samples per member

- **What happens.** A two-variable model needs 20 MB per member in single precision, even for 100 steps. clODE doesn't compare the request with device memory.
- **Until it's fixed.** Set `max_store`.
- **Fix.** *Decision:* [size it from the span](decisions.md#clear-answers) for fixed steps, which gave identical traces for three spans and strides. [Adaptive steps](decisions.md#default-limits) need a budget.

### A trace stays readable at executor level after `set_tspan`

- **What happens.** After `set_tspan((2, 3))` an executor-level read returned the old trace, while the public call raised `ValueError`.
- **Cause.** Executor reset doesn't clear trace validity, so the public check relies on the simulator's cache.
- **Until it's fixed.** Read traces through the public simulator.
- **Fix.** Clear the executor's trace validity on reset and test an executor-level read after the edit.

### Each solve is one launch

- **What happens.** No progress, cancel or partial results until it ends.
- **Until it's fixed.** [Split the time span](plans/long-runs.md#what-already-works) and repeat `features()`. This doesn't suit runs with an event goal.

## Models and translation

### Translated models can compute something else

- **What happens.**
  - *Python.* `1 / 2` and `a / 2` with `a: float = 3` become C integer division and `int a = 3`. With `v = 4`, `v * (1/2)`, `v ** (1/2)` and `0.0 + a/2` gave 0, 1 and 1 on the device where Python gives 2, 2 and 1.5.
  - *XPP.* `1/2` truncates to 0. Decimal literals get an `f` suffix even in double precision, so `1.00000001 - 1.0` became 0 and `-0.1*k*x` used the single-precision 0.1. `1.0e-5` becomes `1.0fe-5` and fails to build. With `k = 2` and a parameter `k0 = 3`, `k^20` became `k*k0` instead of 1,048,576. `y/k^2` becomes `y/k*k`, which the user guide already warns about.
  - Both give no warning.
- **Cause.** `OpenCLBinaryOperation` in [`problem/python.py`](../clode/problem/python.py) emits C `/` without promotion, and a local's annotation is replaced by its initializer's type. [`format_opencl_rhs`](../clode/problem/xpp.py) rewrites XPP text by pattern.
- **Until it's fixed.** Write decimal operands (`1.0 / 2.0`) and float initializers (`3.0`), write `y/(k^2)`, use single-digit exponents and check `ivp.rhs_source.text` before trusting a result.
- **Fix.** Typed arithmetic and name checks [shared by both translators](plans/models.md#translation-traps). Compare a one-step device result with `ivp(t, x)` for each expression above. Changelog.

### Python functions differ from the device

- **What happens.** Evaluating a model on the host (`ivp(t, x)`, `evaluate_rhs`, and so SciPy's `solve_ivp`) uses Python versions of OpenCL functions. `-3 % 2` (1 against −1), `remainder(7, 4)` (3 against −1), `round(2.5)` (2 against 3), `ilogb(0.75)` (0 against −1) and `nextafter(1, 2)` (1.0 against 1.0000000000000002) disagree, and `rootn(-8, 3)` raises on the host and gives −2 on the device. `round(x, ndigits=1)` loses its keyword. `sincos` is accepted but fails to build.
- **Until it's fixed.** Compare one step on both before relying on host values.
- **Fix.** Follow C semantics in [`builtins.py`](../clode/problem/builtins.py) and [`python.py`](../clode/problem/python.py). Add a parity test that compares adjacent floats for every builtin.

### Python models can't use `if`

- **What happens.** The converter raises `TypeError`.
- **Until it's fixed.** Use `heaviside` or write the right-hand side in OpenCL.

### XPP import is limited and can change an equation

- **What happens.** It ignores `@` settings, supports only some exponents, [overwrites a `.cl` file](../docs/xpp_files.md) with the same name and can [compute something else](#translated-models-can-compute-something-else), for example `y/k^2` as `y/k*k`, with no warning.
- **Until it's fixed.** Write `y/(k^2)`, work on a copy and inspect the generated equations.
- **Fix.** Options for XPP import are [being explored](plans/models.md#which-formats-and-frameworks).

## Kernels, builds and devices

### Model names clash with stepper macros

- **What happens.** The adaptive steppers define unprefixed constants such as `A2`, `B1`, `C1` and `E1`, and `C1` expands to the unparenthesized `35/384`. A raw model that defaults `C1` with `#ifndef C1` gave 0.0911 under Dormand–Prince and 2 under RK4. A Python local named `C1` fails to build.
- **Until it's fixed.** Prefix model macros and locals.
- **Fix.** Prefix or undefine the tableau macros after use. Build one model under every stepper.

### A changed header is not noticed

- **What happens.** The build key made in [`source_builder.py`](../clode/_opencl/source_builder.py) covers the RHS text and shipped kernels, not files they `#include`. After `RATE` changed from 1 to 3 in an included header, a new build with an unchanged key reused the old program and gave 1.0, and a fresh process gave 3.0.
- **Until it's fixed.** Restart Python after editing an included file.
- **Fix.** Hash included files. The same rule applies to a [disk cache](plans/kernels.md#keeping-programs-between-sessions).

### The Intel CPU can crash on a feature launch

- **What happens.** An absolute threshold-crossing model with three states, no auxiliary variables, RK4 and 256 members ended the Python process with exit code `0xC0000005` in the `features` launch. It did so in all four runs at each of nine retention sizes from 0 to 2,000, in both precisions. The GPU passed in single precision, the only GPU precision tried. A one-state model with 200 members ran on the same CPU, so ensemble size and model are not yet separated. The [installation guide](../docs/install.md#known-runtime-issues) records that a model with an auxiliary variable crashed too, so zero-length arrays are not the cause. Retaining 5,000 events passed in single precision and failed with a stack overflow, `0xC00000FD`, during observer initialization in double.
- **Until it's fixed.** Use another validated device for these ensembles.
- **Fix.** Vary the ensemble size, local size and auxiliary count in subprocesses.

### Retained events use private memory

- **What happens.** 256 members with 100,000 retained records each failed on the GPU with `OUT_OF_RESOURCES`, without naming the setting. 20,000 worked.
- **Until it's fixed.** Lower the retention or the ensemble size.

### Zero-length arrays

- **What happens.** Some observers declare [zero-length arrays](../docs/install.md#known-runtime-issues) when a model has no auxiliary variables, and compilers can warn about them or reject them.

### Struct order

- **What happens.** With retained events, five observers (both threshold, both Schmitt and neighborhood) place the event arrays after the history, while the [host descriptor](../clode/_opencl/observer_metadata.py) appends them later. Total sizes are equal and results are unaffected, because the host never reads the fields.
- **Until it's fixed.** Check offsets before reading kernel state.
- **Fix.** Match the fields and compare [kernel offsets with host offsets](reference/opencl.md#structs-and-execution-changes) for all seven observers.

PoCL 7.2 miscounts loops in a separate integer-only test. The [installation guide](../docs/install.md#known-runtime-issues) has the advice.

## Examples and tests

| Issue | Fix |
| --- | --- |
| [spike_counting.py](../examples/spike_counting.py) reshapes to `(nx, ny)`. The map would be scrambled if `nx` and `ny` differed. It also never checks status. | Copy the handling from the [guide](../docs/spike_counting.md), which does both correctly. |
| [observe_sine_curve.py](../examples/observe_sine_curve.py) raises `ValueError`. It passes slope thresholds that the absolute Schmitt detector rejects. It also declares `aux=['dx']` without writing it, passes normalized levels to the absolute detector and iterates event times without allowing for a single event. | Choose explicit levels with `SchmittTriggerConfig`, check both transitions against the sine and status, or retire it. |
| [phase_response_curve.py](../examples/phase_response_curve.py) raises `ValueError: no field of name mean period` because the field is `"period mean"`. It also has invalid escapes in two labels, an unused import, legacy keywords and no status check. | Read the field as `output.get_var_mean("period")`, use raw strings and `NeighborhoodReturnConfig`, and check `get_status()`. With the field fixed, all 128 members ended `TERMINAL_EVENT_REACHED`. |
| [single_precision_accuracy.py](../examples/single_precision_accuracy.py) prints that a shared interpolation helper is a candidate for future improvement, although the turn interpolation shipped. Its threshold line adds `x_global_min` twice when `x_down_threshold` is 0. | Update the printed takeaway and parenthesize the expression. |
| [fast_and_slow.py](../examples/fast_and_slow.py) is an unfinished stub that prints `Foo`. | Finish it or retire it. |
| The source distribution includes `test/test_*.py` but not `conftest.py`, the subdirectories or the `.cl` fixtures. In an unpacked 0.10.0 sdist, `pytest --collect-only` gave 31 tests and 15 collection errors. | Add `prune test` to `MANIFEST.in`, as the [test guide](../test/README.md) implies, and check the unpacked sdist. |
| The [executor tests](../test/test_opencl_executors.py) run only in the full suite or when named. | Add them to a [bundle](../tools/run_test_bundle.py) that runs before a release. |

### Gaps in the tests

Every issue above also needs a [test](MAINTENANCE.md#known-issues-and-their-tests). These gaps have no issue of their own.

- No test pins the order of Euler, Heun or Bogacki–Shampine.
- None runs transient, trajectory, the event observers or XPP in double precision.
- None compares event observers or `TrajectorySimulator` members with solo solves. They matched when compared by hand.
- None checks the order of a crossing time at a level where the curvature is nonzero.
- `test_opencl_builtins.py` compares at `atol=1e-7`, which hides small differences. Some tests omit `get_status()`.
- `test_aux_values.py` is weak and misnamed. Several tests use paths relative to the working directory.
