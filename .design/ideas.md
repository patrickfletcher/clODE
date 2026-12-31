# Ideas

Things nobody has taken up yet. This is their only home, so an idea leaves only when it becomes a [job](roadmap.md), a [decision](decisions.md) or part of a [plan](plans/), or when the user cuts it. A line here is not a promise. To take one up, agree on it with the user, then move it. Add new thoughts to the [inbox](#inbox).

## One solver and its outputs

- Choose which states and auxiliaries are kept at each event
- Change how many events are saved without a rebuild
- Fewer writes to global memory while saving traces and events
- Solver diagnostics grouped in one read-only object
- More work counters: right-hand side calls, rejected steps, Jacobians, linear solves
- Look inside observer state for debugging

## Kernels and compilation

- One solution buffer shared by steppers and observers
- Explicit address spaces and sizes in shared kernel helpers
- Vector types, fused multiply-add and compiler options
- State per work-group or in shared memory instead of per work-item
- Memory pools, device-side fill and mapped transfers
- PyOpenCL arrays, reductions and scans for support tasks
- Capture a failing kernel call so it can be replayed
- Clearer device selection and driver diagnostics
- Models with no auxiliaries, or no saved events, on strict compilers
- Several devices at once, with a result-ordering contract
- Ship precompiled kernels or an intermediate form such as SPIR-V

## Long and large runs

- Save a run and resume it in a new Python session

## Numerical methods

- Bounds on states, as in XPP
- Tolerances for each variable, and help with scaling a model
- Better event interpolation, using slopes or three points. A cubic Hermite crossing helper, `cubicHermiteInterpTimeOfValue`, is already in the utilities, unused and unmeasured.
- Extra-precision helpers and mixed precision where an error is shown
- Stochastic rounding

## Measurements

- Poincaré sections on a hyperplane, not only a coordinate level (an existing kernel TODO)
- Online quantiles with the P² algorithm (an existing kernel TODO)
- Build detectors from reusable event and measurement parts
- Auxiliary variables as triggers or measurements
- Computed features, such as amplitude or a ratio
- Variance and other running statistics
- How many intervals a summary used, and which secondary events are valid
- Choose maxima, minima or both
- A rule for flat turns and for turns seen from values instead of slopes
- When a [neighborhood return](../docs/observers.md#how-neighborhood-returns-are-timed) marks one cycle: entry or exit, center, radius, step size and coordinates that never change
- Phase locking to a forcing signal
- Time to first passage or escape
- Basins of attraction
- Finite-time Lyapunov exponents and sensitivity to a perturbation
- Stability of a cycle
- Equilibria and nullclines

## Random numbers and sampling

- Let the user choose a generator
- Quasi-random noise, to need fewer members for an average

## API and defaults

- Typing cleanup and one place for defaults
- A Python home for steppers, like the one observers have

## Applications

Gridtool ideas belong in its own repository. [What it needs from clODE](plans/applications.md#gridtool) belongs here.

- Plotting recipes, and later optional helpers
- Keep a map on the device for display through OpenGL

## Models and import

- Read XPP run settings
- Fewer limits on Python models, such as `if` statements
- Timed changes: pulses, steps and forcing that keep the clock
- Changes triggered by an event
- Write a model back to Python or XPP
- Hand a state and parameter set to XPP or AUTO
- Other model formats

## Tests, docs and paper

- More exact solutions, convergence and precision checks
- Exact models in place of artificial sine waves in observer tests
- Tests of rebuild rules, observer storage and compiled steppers
- Review what each test is for. Remove weak and duplicate checks.
- Speed and memory benchmarks that anyone can rerun
- Comparison with other packages on the same task
- Interesting dynamical-systems examples
- Easier OpenCL installation advice
- Tests that work from the source archive
- Citation file, code of conduct and GitHub project details
- Regular checks of dependencies, supported Python versions and CI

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
