# Known issues

- **Adding.** Include only bugs you can reproduce. Say what happens, what to do meanwhile and how to check a fix. Unconfirmed reports go in the [inbox](ideas.md#inbox).
- **Fixing.** Remove the entry in the same PR and add a test that fails without the fix. Add a changelog entry if results change.
- **Discussing or handing off.** Open a GitHub issue and link it from the entry.

Bugs and limits to check before choosing a fix or opening an issue. The [roadmap](roadmap.md#work-streams) says what is ready. Driver advice for users stays in the [installation guide](../docs/install.md#known-runtime-issues).

The wrong results and timings were reproduced on 29 December 2026 with the 0.10.0 package code on an NVIDIA RTX A4000 laptop GPU. Other limits come from the code and user guides.

## Wrong or misleading results

### Different seeds share noise paths

- **What happens.** With 1,024 members, seeds 42 and 43 gave 1,023 identical paths, shifted by one member. The same seed gives different paths when the ensemble size changes. Neighboring members are also correlated early in a run, by as much as 0.33 after one step.
- **Cause.** [`_make_rng_state`](../clode/_opencl/executors.py) starts member `i` of `N` from `seed + i` and `seed + N + i`.
- **Until it's fixed.** Space seeds by at least the ensemble size. That avoids shared paths but leaves the early correlation. The [Ornstein–Uhlenbeck guide](../docs/Ornstein-Uhlenbeck_process.md) suggests comparing several seeds without this warning.
- **Fix.** [Hash the seed and member ID](plans/random-numbers.md#1-fix-seeding). Seeded results will change, so add a changelog entry.

### A seed is lost when the ensemble is resized

- **What happens.** `seed_rng(42)` followed by a change in ensemble size gives different noise on every run, with no warning.
- **Cause.** Resizing allocates new buffers. `set_problem_data` in the [executor](../clode/_opencl/executors.py) fills them from a new random seed because nothing kept the old one.
- **Until it's fixed.** Call `seed_rng()` after `set_ensemble()` or `set_repeat_ensemble()`.
- **Fix.** Remember the seed and apply it to the new buffers. Do this with the seeding fix above.

### A blow-up can be reported as completed

- **What happens.** The exact solution of `x' = x²` from `x = 1` becomes infinite at `t = 1`. Over `[0, 2]`, Euler, Heun and RK4 return `inf` with status `COMPLETED`. Dormand–Prince stops near `t = 1` with `STEPPER_FAILED`. In a feature table such a run can have an infinite range and pass for active. After a transient it can look quiet instead.
- **Cause.** The [adaptive wrapper](../clode/kernels/steppers/adaptive_explicit_step.clh) rejects nonfinite trials. The [fixed-step wrapper](../clode/kernels/steppers/fixed_explicit_step.clh) has no such check.
- **Until it's fixed.** Check final states with `np.isfinite` as well as `get_status()`.
- **Fix.** Stop at the first nonfinite state and report `STEPPER_FAILED`. Measure the cost of checking every step.

### Conflicting settings are ignored silently

- **What happens.** Passing `solver_parameters=SolverParams(dt=0.01)` with `max_steps=5` leaves `max_steps` at 1,000,000.
- **Cause.** `_resolve_solver_params` in the [settings module](../clode/simulation/params.py) returns the bundle and drops the keywords.
- **Until it's fixed.** Use one form or the other. Confirm with `get_solver_parameters()`.
- **Fix.** Needs a [decision](api.md#decisions). An error is the suggested answer.

## Limits to plan around

| Limit | What it means | What to do for now |
| --- | --- | --- |
| Each solve is one launch | No progress, cancel or partial results until it ends. | [Split the time span](plans/long-runs.md#what-already-works) and repeat `features()`. This doesn't suit runs with an event goal. |
| Trajectories reserve 1,000,000 samples per member | A two-variable model needs 20 MB per member in single precision, even for 100 steps. clODE doesn't compare the request with device memory. | Set `max_store`. A [new default](api.md#decisions) needs a choice. |
| Results pass through Python lists | For 400,000 members and 20 features the solve took 0.55 s, the device copy 0.02 s and `get_observer_results()` 0.5 s. | Fetch only when needed. The [executor getters](../clode/_opencl/executors.py) can return arrays instead. |
| New parameters keep the last state and reset every clock | A reused simulator starts the next batch where the last one ended. A member that stopped early [skips ahead](reference/continuation.md#what-continues) to the shared start time. | Pass `variables` with `parameters` to start fresh. Check attained times before changing parameters partway through an experiment. |
| Every new simulator recompiles | Creating a second identical simulator took 1.7 s for the burst model, 1.5 s of it in the compiler. Each one has its own context and [program cache](../clode/_opencl/program_cache.py). | Reuse one simulator and restate its initial state. [Sharing programs](plans/kernels.md) is ready to do. |
| Step limits ignore the model's time unit | `dtmax` is 0.5 and `max_steps` is 1,000,000 by default. A slow model in milliseconds can take far more steps than it needs, or stop early without a warning. | Set `dtmax` for your model and check `get_status()`. A [better default](api.md#open) needs a choice. |
| Python models can't use `if` | The converter raises `TypeError`. | Use `heaviside` or write the right-hand side in OpenCL. |
| XPP import is limited and can change an equation | `y/k^2` becomes `y/k*k`, with no warning. It also ignores `@` settings, supports only some exponents and [overwrites a `.cl` file](../docs/xpp_files.md) with the same name. | Write `y/(k^2)`, work on a copy and inspect the generated equations. Options for XPP import are [being explored](plans/models.md#which-formats-and-frameworks). |
| Some turns and crossings are missed | [Flat minima](../docs/observers.md#how-detection-works) and pairs of crossings inside one step go undetected. | Refine the step. A rule for flat turns is an [open question](ideas.md#measurements). |
| An all-zero secondary record looks like padding | Primary counts can't show which minima or down transitions are valid. | See [missing measurements](../docs/observers.md#missing-measurements). |
| `min_imi` and `eps_dx` do nothing | They are accepted only for compatibility. | Use the settings of the chosen [observer](../docs/observers.md#observer-parameters). |

**Devices and compilers.** These come from earlier reports. PoCL 7.2 miscounts loops in a separate test. An Intel CPU driver on Windows crashed on some large normalized Schmitt ensembles. Both are in the [installation guide](../docs/install.md#known-runtime-issues). Some observers declare [zero-length arrays](../docs/install.md#known-runtime-issues) when a model has no auxiliary variables. Compilers can warn about them or reject them. The host description of normalized Schmitt state [orders its fields differently](reference/opencl.md#structs-and-execution-changes) from the kernel, so check offsets before reading them.

## Examples and tests

| Issue | Fix |
| --- | --- |
| [spike_counting.py](../examples/spike_counting.py) reshapes to `(nx, ny)`. The map would be scrambled if `nx` and `ny` differed. It also never checks status. | Copy the handling from the [guide](../docs/spike_counting.md), which does both correctly. |
| [observe_sine_curve.py](../examples/observe_sine_curve.py) raises `ValueError`. It passes slope thresholds that the absolute Schmitt detector rejects. | Choose explicit levels and check both transitions against the sine, or retire it. |
| The [executor tests](../test/test_opencl_executors.py) run only in the full suite or when named. | Add them to a [bundle](../tools/run_test_bundle.py) that runs before a release. |
