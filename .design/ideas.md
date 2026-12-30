# Ideas

Current and earlier ideas in one place, grouped by [work stream](roadmap.md#work-streams). None has been cut yet.

**Next: a scope review.** Read the whole list, then mark each row **In**, **Later**, **Park** or **Cut**. Until then a row here is not a promise.

- **Roadmap** means the job already has a row there. **Plan** means a plan describes it. **Here** means this is its only home.
- After the review, *In* goes to the roadmap, *Park* stays here and *Cut* is deleted. Git keeps the rest.
- Add new thoughts to the [inbox](#inbox) at any time.

## One solver and its outputs

| Idea | Where | Scope |
| --- | --- | --- |
| Features and traces from the same steps, for diagnostics, figures and noisy runs | [Roadmap](roadmap.md#one-solver) | |
| One driver with optional parts: warmup, samples, events, reductions | [Plan](plans/unified-solver.md#ways-to-organize-the-kernels) | |
| A family of kernels, or one kernel specialized for each request | [Plan](plans/unified-solver.md#ways-to-organize-the-kernels) | |
| One simulator that owns the context, buffers and all kernel families, built on first use, with replay or a shared loop for combined requests | [Plan](plans/unified-solver.md#one-object-that-owns-several-kernels) | |
| Save only chosen variables | [Roadmap](roadmap.md#one-solver) | |
| Save traces only for chosen members | [Roadmap](roadmap.md#one-solver) | |
| Return only the features a study needs | [Plan](plans/unified-solver.md#selective-threshold-outputs) | |
| Output at requested times | [Roadmap](roadmap.md#one-solver) | |
| Dense output from the method's own interpolant. How accurate does it need to be? | [Plan](plans/numerics.md) | |
| Choose which states and auxiliaries are kept at each event | Here | |
| Change how many events are saved without a rebuild | Here | |
| Fewer writes to global memory while saving traces and events | Here | |
| Solver diagnostics grouped in one read-only object | Here | |
| More work counters: right-hand side calls, rejected steps, Jacobians, linear solves | Here | |
| Look inside observer state for debugging | Here | |
| Immutable NumPy snapshots, then one result per solve that owns its arrays and keeps deferred buffers alive until fetched | [API design](api.md#open) | |

## Kernels and compilation

| Idea | Where | Scope |
| --- | --- | --- |
| Share compiled programs between simulators | [Roadmap](roadmap.md#kernels-and-compilation) | |
| Keep compiled programs between Python sessions | [Roadmap](roadmap.md#kernels-and-compilation) | |
| Compile the model apart from the solver, then link them | [Plan](plans/kernels.md) | |
| Generate or specialize source in Python instead of relying on `#define` and `#include` | [Plan](plans/kernels.md) | |
| Decide which settings are fixed at build time and which can change at run time | [Plan](plans/kernels.md) | |
| Measure registers, private memory and build time for each method and observer | [Roadmap](roadmap.md#kernels-and-compilation) | |
| One solution buffer shared by steppers and observers | Here | |
| Explicit address spaces and sizes in shared kernel helpers | Here | |
| Vector types, fused multiply-add and compiler options | Here | |
| State per work-group or in shared memory instead of per work-item | Here | |
| Memory pools, device-side fill and mapped transfers | Here | |
| PyOpenCL arrays, reductions and scans for support tasks | Here | |
| Capture a failing kernel call so it can be replayed | Here | |
| Clearer device selection and driver diagnostics | Here | |
| Models with no auxiliaries, or no saved events, on strict compilers | Here | |
| Several devices at once, with a result-ordering contract | Here | |
| Ship precompiled kernels or an intermediate form such as SPIR-V | Here | |

## Long and large runs

| Idea | Where | Scope |
| --- | --- | --- |
| See progress, cancel and keep the work done so far | [Roadmap](roadmap.md#long-and-large-runs) | |
| Leave finished members alone while others continue | [Roadmap](roadmap.md#long-and-large-runs) | |
| Batches that fit in device memory | [Roadmap](roadmap.md#long-and-large-runs) | |
| Estimate memory per member before a run | [Plan](plans/long-runs.md) | |
| Split by number of steps as well as by time | [Plan](plans/long-runs.md#open-questions) | |
| Show features so far, or for each piece | [Plan](plans/long-runs.md#open-questions) | |
| Stream trace pages while the run continues | [Roadmap](roadmap.md#long-and-large-runs) | |
| Overlap copies with computation | [Roadmap](roadmap.md#long-and-large-runs) | |
| Save a run and resume it in a new Python session | Here | |

## Numerical methods

| Idea | Where | Scope |
| --- | --- | --- |
| Test methods on standard published problems | [Roadmap](roadmap.md#numerical-methods) | |
| PI and PID step-size controllers. The `soderlind-controller` branch has an early attempt. | [Roadmap](roadmap.md#numerical-methods) | |
| More explicit pairs. HE12 and Cash–Karp headers exist but aren't registered steppers. | [Plan](plans/numerics.md) | |
| Low-storage implementations | [Plan](plans/numerics.md) | |
| Butcher tableaux as the source of coefficients | [Plan](plans/numerics.md) | |
| Stabilized explicit methods for moderately stiff models | [Plan](plans/numerics.md) | |
| Linearly implicit (Rosenbrock) methods | [Plan](plans/numerics.md) | |
| Fully implicit methods | [Plan](plans/numerics.md) | |
| Exponential and multistep methods | [Plan](plans/numerics.md) | |
| Jacobians and derivatives from an existing package | [Plan](plans/numerics.md#jacobians) | |
| Small linear and nonlinear solves on the device | [Plan](plans/numerics.md) | |
| Better methods for stochastic models than Euler–Maruyama | [Plan](plans/numerics.md) | |
| Bounds on states, as in XPP | Here | |
| Tolerances for each variable, and help with scaling a model | Here | |
| Better event interpolation, using slopes or three points. A cubic Hermite crossing helper is already in the utilities, unused and unmeasured. | [Reference](reference/observers.md#returned-fields) | |
| Finite checks in the step loop, and controllers that keep a rejection history on a GPU | [Plan](plans/numerics.md#finite-checks-in-the-step-loop) | |
| Extra-precision helpers and mixed precision where an error is shown | Here | |
| Stochastic rounding | Here | |

## Measurements

| Idea | Where | Scope |
| --- | --- | --- |
| Return maps from directed crossings | [Roadmap](roadmap.md#measurements) | |
| A second-order rule for time means, or the mean as an integrated state | [API design](api.md#open) | |
| Report calibration status for normalized observers | [API design](api.md#open) | |
| Poincaré sections on a hyperplane, not only a coordinate level (an existing kernel TODO) | Here | |
| Online quantiles with the P² algorithm (an existing kernel TODO) | Here | |
| Custom event detectors written in Python ([#45](https://github.com/patrickfletcher/clODE/issues/45)) | [Roadmap](roadmap.md#measurements) | |
| Build detectors from reusable event and measurement parts | Here | |
| Auxiliary variables as triggers or measurements | Here | |
| Computed features, such as amplitude or a ratio | Here | |
| Variance and other running statistics | Here | |
| How many intervals a summary used, and which secondary events are valid | Here | |
| Choose maxima, minima or both | Here | |
| A rule for flat turns and for turns seen from values instead of slopes | Here | |
| When a [neighborhood return](../docs/observers.md#how-neighborhood-returns-are-timed) marks one cycle: entry or exit, center, radius, step size and coordinates that never change | Here | |
| Phase locking to a forcing signal | Here | |
| Time to first passage or escape | Here | |
| Basins of attraction | Here | |
| Finite-time Lyapunov exponents and sensitivity to a perturbation | Here | |
| Stability of a cycle | Here | |
| Equilibria and nullclines | Here | |

## Random numbers and sampling

| Idea | Where | Scope |
| --- | --- | --- |
| Independent noise for every seed and member | [Roadmap](roadmap.md#random-numbers-and-sampling) | |
| An example showing how noise blurs a feature | [Roadmap](roadmap.md#random-numbers-and-sampling) | |
| Counter-based generators such as Philox | [Roadmap](roadmap.md#random-numbers-and-sampling) | |
| Let the user choose a generator | Here | |
| Latin hypercube, Sobol and Halton designs | [Plan](plans/random-numbers.md#3-sample-parameters) | |
| Grids, random clouds around a point, and planes through a base point | [Plan](plans/random-numbers.md#3-sample-parameters) | |
| Quasi-random noise, to need fewer members for an average | Here | |

## API and defaults

| Idea | Where | Scope |
| --- | --- | --- |
| Give each setting one home | [API design](api.md#give-every-setting-one-home) | |
| One result object | [API design](api.md#open) | |
| Remove the old adapters in one release | [Roadmap](roadmap.md#api-and-defaults) | |
| Warn when members stop unexpectedly | [API design](api.md#open) | |
| Better defaults for trace storage and step limits | [API design](api.md#open) | |
| Say whether a new ensemble starts fresh or continues | [API design](api.md#open) | |
| A named table of defaults and bounds | [API design](api.md#open) | |
| IDs that follow members through filters and batches | [API design](api.md#open) | |
| Settings that belong to one method or observer | [API design](api.md#open) | |
| Clear rules for resizing and broadcasting an ensemble | [API design](api.md#open) | |
| Check settings first and apply them together, so a rejected edit changes nothing | [API design](api.md#open) | |
| One rule for the shape of a single-member result | [API design](api.md#open) | |
| Typing cleanup and one place for defaults | Here | |
| A Python home for steppers, like the one observers have | Here | |

## Applications

| Idea | Where | Scope |
| --- | --- | --- |
| Example scripts that behave like an explorer and a database | [Roadmap](roadmap.md#applications) | |
| Enough saved information to repeat a run or figure | [Plan](plans/applications.md) | |
| Plotting recipes, and later optional helpers | Here | |
| Keep a map on the device for display through OpenGL | Here | |

Gridtool ideas belong in its own repository. [What it needs from clODE](plans/applications.md#gridtool) belongs here.

## Models and import

| Idea | Where | Scope |
| --- | --- | --- |
| Choose which formats and frameworks to exchange with | [Roadmap](roadmap.md#models-and-import) | |
| Finish or improve the Lark-based XPP parser | [Plan](plans/models.md#which-formats-and-frameworks) | |
| Read XPP run settings | Here | |
| Use one Python model in clODE and SciPy. `ivp(t, x)` and `solve_ivp` already work. What remains is making the host and device results [agree](plans/models.md#translation-traps). | [Plan](plans/models.md#translation-traps) | |
| Fewer limits on Python models, such as `if` statements | Here | |
| Timed changes: pulses, steps and forcing that keep the clock | Here | |
| Changes triggered by an event | Here | |
| One internal model representation for Python, OpenCL and XPP | [Roadmap](roadmap.md#models-and-import) | |
| Simplify expressions, or improve their precision, before generating OpenCL | [Plan](plans/models.md#a-shared-model-representation) | |
| Typed arithmetic and name checks shared by the Python and XPP translators | [Plan](plans/models.md#translation-traps) | |
| Write a model back to Python or XPP | Here | |
| Hand a state and parameter set to XPP or AUTO | Here | |
| Other model formats | Here | |

## Tests, docs and paper

| Idea | Where | Scope |
| --- | --- | --- |
| A short JOSS paper | [Roadmap](roadmap.md#tests-docs-and-paper) | |
| Repair the examples that are wrong or misleading | [Roadmap](roadmap.md#tests-docs-and-paper) | |
| Run the executor tests before a release | [Roadmap](roadmap.md#tests-docs-and-paper) | |
| More exact solutions, convergence and precision checks | Here | |
| Exact models in place of artificial sine waves in observer tests | Here | |
| Tests of rebuild rules, observer storage and compiled steppers | Here | |
| Review what each test is for. Remove weak and duplicate checks. | Here | |
| Speed and memory benchmarks that anyone can rerun | Here | |
| Comparison with other packages on the same task | Here | |
| Interesting dynamical-systems examples | Here | |
| Easier OpenCL installation advice | Here | |
| Tests that work from the source archive | Here | |
| Citation file, code of conduct and GitHub project details | Here | |
| Regular checks of dependencies, supported Python versions and CI | Here | |

## Inbox

Add a rough idea or an unconfirmed bug here. Give it a home when its scope is clear.

**Unconfirmed.** Each was read from the code or seen once. Reproduce it, then move it to [known issues](known-issues.md) or drop it.

- A model that reads `w[0]` with `num_noise = 0` gets an uninitialized value, because the loops allocate a placeholder and skip filling it. Require a validation error for a mismatched translated model.
- A neighborhood observer's `{var}0` reports the initial state when no anchor was found. This was seen on a monotone rising trace.
- Absolute thresholds accept NaN and would never trigger. Seen in one run.
- Normalized neighborhood coordinates with a near-constant variable, noise slopes with `local_max`, and the history across a `set_tspan` gap are untested.
- `mod` is defined for device code in `python.py` but missing from [`builtins.py`](../clode/problem/builtins.py), so `evaluate_rhs` and `solve_ivp` would raise `NameError`.
- Small runtime items:
  - a local named `float` or a helper named `min` fails to compile, and duplicate auxiliary names fail at readback;
  - a negative platform or device ID selects from the end;
  - the helper that captures warnings keeps an existing handler;
  - `copy` of a simulator shares its executor, and `pickle` and `deepcopy` raise `TypeError` on the context;
  - `to_ndarray('aux')` raises `AttributeError` when there are no auxiliaries;
  - there is no public stepper setter, so changing the method means building a new simulator;
  - SciPy calls use the constructor's defaults unless parameters are passed.
- Possibly dead code. Remove it and run the release and extended bundles:
  - `observers/observer_template.clh` and `steppers/adaptive_rkck.clh`, which nothing includes or registers, and `adaptive_he12.clh`, included under `HEUN_EULER` but not registered;
  - `minIMI` and `eps_dx`, packed into the observer parameters on every solve and never read;
  - fifteen unused helpers in `clODE_utilities.cl` and `observers.cl`, commented-out blocks, and a garbled comment at `clODE_utilities.cl:153`;
  - `OpenCLType.__neq__` in `python.py`, which is probably a typo for `__ne__`, the `< (3, 9)` branches, and unused imports.
- The `paper` target in the [Makefile](../Makefile) writes `$(id -u):$(id -g)`, which Make reads as its own variables. Check with `make -n paper`.
- [`spike_counting.py`](../examples/spike_counting.py) hardcodes a GPU, unlike the guide. Run it on a CPU-only host.
- [`visualize_events_threshold2.py`](../examples/visualize_events_threshold2.py) computes its threshold lines from the live pass instead of the warmup and picks the wrong branch when `x_down_thresh` is 0.
