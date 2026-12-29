# Kernels and compilation

**Goal.** Understand what we compile, why it takes so long and which parts could be reused. Then choose how to build a [family of kernels](unified-solver.md#ways-to-organize-the-kernels). Status is on the [roadmap](../roadmap.md#kernels-and-compilation).

## How it works today

[`SourceBuilder`](../../clode/_opencl/source_builder.py) joins the kernel files and the model into one source and compiles it as a unit. `#define` options select the precision, stepper, observer, model size and number of saved events. Changing any of them, or the model, rebuilds everything.

The [program cache](../../clode/_opencl/program_cache.py) belongs to one simulator. A second simulator with the same model starts over.

| Part | Depends on the model? |
| --- | --- |
| Arithmetic, time and random number helpers | Only on precision |
| Stepper, observer and solve loop | On the number of states, parameters, auxiliaries and noise terms |
| Right-hand side | Yes |

## What we have measured

These come from the [burst model](../../docs/spike_counting.md) on one NVIDIA laptop GPU and one Intel CPU. Treat them as a starting point.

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

## Keep in mind

- Give each simulator its own kernel objects, even when programs are shared, because arguments are set on them.
- Use what PyOpenCL offers for caching, diagnostics and capturing a failed call before writing our own.
- Keep direct control of programs, kernels, buffers and queues for the solver itself.
- Compare results as well as speed. Compiler options can change event decisions.
