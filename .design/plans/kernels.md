# Kernels and compilation

**Goal.** Understand what we compile, why it takes so long and which parts could be reused. Then choose how to build a [family of kernels](unified-solver.md#ways-to-organize-the-kernels). Status is on the [roadmap](../roadmap.md#kernels-and-compilation).

## How it works today

[`SourceBuilder`](../../clode/_opencl/source_builder.py) joins the kernel files and the model into one source and compiles it as a unit. `#define` options select the precision, stepper, observer, model size and number of saved events. Changing any of them, or the model, rebuilds everything.

The [program cache](../../clode/_opencl/program_cache.py) belongs to one simulator. A second simulator with the same model starts over. The [runtime](../../clode/_opencl/runtime.py) creates a new `cl.Context` for every simulator, and OpenCL can't use a program in a context other than the one that built it.

The build key made by `SourceBuilder` covers precision, stepper, kernel kind, shape, the shipped kernel tree, the right-hand side text, observer defines and variant, event capacity and debug mode. It does not cover files that the model `#include`s, so a [changed header can be missed](../known-issues.md#a-changed-header-is-not-noticed).

| Part | Depends on the model? |
| --- | --- |
| Arithmetic, time and random number helpers | Only on precision |
| Stepper, observer and solve loop | On the number of states, parameters, auxiliaries and noise terms |
| Right-hand side | Yes |

## What we have measured

These come from the [burst model](../../docs/spike_counting.md) on one NVIDIA laptop GPU and one Intel CPU (0.10.0). Treat them as a starting point.

- A feature program took 1.5 to 2 s to build on the GPU. A final-state program took about 0.3 s.
- PyOpenCL leaves caching to the NVIDIA driver, and identical source still took the full time. On the Intel CPU, PyOpenCL's own cache cut a repeat build to 0.01 s.
- Loading a saved binary on the GPU cut the time to a first result from 2.0 s to 0.4 s, with identical results.
- Compiling the model separately and linking took 0.8 s instead of 2.0 s on the GPU. Results were identical and run time was within about 5%. It gave no gain on the CPU.

## Questions to answer

1. Which parts can be compiled once and reused? Would a [shared model representation](models.md#a-shared-model-representation) help? Does linking stop the compiler from optimizing across the join?
2. Which settings should be fixed at build time, and which could change at run time without slowing the solve?
3. How many registers and how much private memory does each method and observer use? When does that limit speed or model size?
4. Is source easier to understand and test when Python generates it, or with `#define` and `#include`?
5. How should saved programs be stored, checked and cleared when the driver, device, options or source change?

**Done when** we can say what each choice costs, on a GPU and a CPU, and recommend one way to organize the kernels.

## Sharing programs between simulators

There are three ways to avoid compiling the same source twice.

| Option | What it takes | What it risks |
| --- | --- | --- |
| One context per device, shared by simulators | A registry keyed by device, a rule for when the last user releases it, and a choice of one queue per simulator or a shared one | Buffers and programs become tied to a shared object. A failure or leak in one simulator is more visible to the others. |
| A program binary reloaded into each simulator's context | Retrieve the binary after the first build and rebuild from it | Binaries depend on the driver and device. The same key and checks as a [disk cache](#keeping-programs-between-sessions) apply. |
| One simulator that owns several kernels, built when first used | The [solver object](unified-solver.md#one-object-that-owns-several-kernels) holds the context, buffers and one program per kernel family | Doesn't help separate instances. A request for features and a trace compiles two programs, about as long as two simulators did. |

Kernel objects stay per simulator in every option, because arguments are set on them. A cached kernel object that two simulators share would mutate each other's arguments.

Two callers that share a runtime could also interleave between setting arguments and launching. That is suspected, not run.

## Offsets and parameter tables

Read from the 0.10.0 code. Nothing this large was run.

- `transient`, `features` and `initializeObserver` compute member offsets with signed `int`, and so does each observer's `finalizeFeatures`. Only `trajectory` uses `size_t`. At 65,536 members, column 32,768 starts at 2³¹ elements.
- Every loop declares `p[N_PAR]`, even for a model with no parameters, and passes the ensemble's parameters as `__constant`. Buffers past the reported limits did run: 262,152 bytes on NVIDIA, which reports 65,536, and more than Intel's 131,072.

Change both to match the [addressing rules](../reference/opencl.md#structs-and-execution-changes).

## Keeping programs between sessions

A saved binary must be keyed by the contents of every source file and header that went into it, the build options, the device and the driver version, and be refused when any of them differs. The in-process key described above lacks the header contents today. Check results against a fresh build, because compiler options can change event decisions.

## Keep in mind

- Use what PyOpenCL offers for caching, diagnostics and capturing a failed call before writing our own.
- Keep direct control of programs, kernels, buffers and queues for the solver itself.
- Compare results as well as speed. Compiler options can change event decisions.
