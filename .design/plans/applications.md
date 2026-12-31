# Applications built on clODE

**Applications are separate projects, each in its own repository.** This page tracks only what they need from clODE. Status is on the [roadmap](../roadmap.md#applications).

## What applications need from clODE

Add a need only when clODE has to change to meet it.

| Need | Used by | Today |
| --- | --- | --- |
| Solve again quickly after changing inputs | Gridtool, databases | A 128 × 128 plane of the [burst model](../../docs/spike_counting.md) took about 0.5 s with one reused simulator (0.10.0, one GPU). A new simulator [recompiles](../known-issues.md#every-new-simulator-recompiles). |
| Say where a run starts: fresh or from the last state | All | A reused simulator [continues silently](../known-issues.md#new-parameters-keep-the-last-state-and-reset-every-clock). [Open decision](../decisions.md#where-a-new-ensemble-starts). |
| Know what happened to each member | All | `get_status()` exists, but nothing prompts you to look. [Open decision](../decisions.md#members-that-stop-early). |
| Match a result to its inputs | All | By position. [IDs](../decisions.md#parked) are parked until batches are built. |
| Look closer at one member | All | Set up a second simulator with the same settings and rerun. [One solver](unified-solver.md) would remove the duplicate setup. |
| Describe each quantity by name, default and bounds | Gridtool, databases | Each application builds its own table. [Parked](../decisions.md#parked) until the scripts below are written. |
| See progress, cancel and keep finished work | Gridtool, databases | Possible by [splitting the time span](long-runs.md#what-already-works) yourself. |
| Run more members than fit in memory | Databases | Split the table yourself. [Batches](long-runs.md) are planned. |
| Repeat a noisy run | Databases, teaching | Needs the [seeding fix](random-numbers.md#1-fix-seeding). |

## The applications

Each entry answers the same questions, so differences are easy to spot.

### Gridtool

- **For.** Exploring a model by hand, one plane of parameters or initial conditions at a time.
- **Inputs.** A plane through a base point. A third quantity steps the plane.
- **Starts from.** Usually the last state, to follow a solution as a parameter changes.
- **Size.** Small grids, solved again and again. Short waits matter most.
- **Looks closer by.** Clicking a point and seeing its trace.
- **Keeps for itself.** Windows, plots, keys, sessions and saved figures.

The [MATLAB version](https://github.com/patrickfletcher/clODE/blob/dac4d033ce2495d82de7a23e1c694cf0d7886641/matlab/gridtool.m) is a useful reference. It has single keys to run a transient, measure, continue, start from random states and step the third quantity. It also has zoom, contours, a marker for the base point and linked traces for several clicked points. It can run the grid on a GPU and the traces on a CPU, and save the current parameters to an XPP file. A clicked point starts from the last state of the nearest cell.

### Model databases

- **For.** Sampling many models, then finding the ones that behave a certain way.
- **Inputs.** A sample over many parameters, with the rest at default values.
- **Starts from.** A stated initial state and a transient, for every batch.
- **Size.** Up to millions of rows, in batches, left to run.
- **Looks closer by.** Filtering on features and rerunning the chosen rows as traces.
- **Keeps for itself.** Filters, classes, files and figures.

### Scripts, notebooks and teaching

- **For.** Answering one question, checking a run or making a clear figure.
- **Inputs.** A few members, or a small sweep.
- **Starts from.** A stated initial state.
- **Size.** Small. Easy to read matters more than fast.
- **Looks closer by.** Plotting a trace with its events and thresholds marked.
- **Keeps for itself.** The explanation and the plot.

### Add another

Copy the six lines above and fill them in. Then add its name to the needs it shares. If nothing in the table changes, clODE already supports it.

## First steps

1. [Share compiled programs](kernels.md) between simulators.
2. Write a short script that behaves like Gridtool without a window. Set a base point, solve a plane, step a third quantity and pull one trace.
3. Write a short script that behaves like a database. Run a table in uneven batches, filter it and rerun chosen rows.
4. Note every place the API gets in the way. Those notes feed the [API decisions](../decisions.md#open).

**Done when**

- a reused simulator and a fresh one give the same table from the same stated start
- a short final batch keeps every row
- each row carries its inputs, initial state, stop reason and time reached
- rerun rows reproduce their deterministic measurements, on a list of rows and on a [rectangular grid](../reference/opencl.md#member-indexing-and-device-layout)

## Keep the protocol with the results

Transient, calibration, observation and timed parameter changes affect state and physical time differently. Record enough to repeat each stage, including the clODE version.
