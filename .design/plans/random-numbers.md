# Random numbers and sampling

**Goal.** A seed and member ID always give the same noise path, whatever the ensemble size, batch, order or saved outputs. Different seeds and members are independent. Status is on the [roadmap](../roadmap.md#random-numbers-and-sampling).

## 1. Fix seeding

[Three problems](../known-issues.md#different-seeds-share-noise-paths) share one cause. We start xoroshiro128+ from small consecutive integers. Its authors [suggest filling the state from SplitMix64](https://prng.di.unimi.it/xoroshiro128plus.c).

- In [`_make_rng_state`](../../clode/_opencl/executors.py), mix the seed, add the member ID and mix again to get the first state word. Flip some bits with a constant and mix once more for the second. Do it on whole arrays so large ensembles stay cheap.
- Keep the seed and reuse it when the ensemble is [resized](../known-issues.md#a-seed-is-lost-when-the-ensemble-is-resized).
- Use the member's position in the full ensemble until we have explicit IDs. A batch must add its offset.

A trial of this recipe gave no repeated states across 200 seeds and 4,096 members. Correlation between neighbors stayed within 0.02 at steps 1, 2, 4, 16 and 64. A first attempt hashed the seed and ID the same way and combined them with XOR. Member 43 of seed 42 then matched member 42 of seed 43, so test swapped pairs.

**Done when** [stochastic tests](../../test/core_numerics/test_stochastic.py) cover:

- nearby seeds and swapped seed and member pairs share no paths
- existing members keep their paths when the ensemble grows
- a seed set before a resize still applies
- neighbors are uncorrelated in the first few steps
- the mean and variance still match theory

## Show what noise does

Adding a little noise to a model and watching its features blur is a common use, and the [Ornstein–Uhlenbeck guide](../../docs/Ornstein-Uhlenbeck_process.md) doesn't show it. That guide checks the method against theory, so keep it for that.

Add a second example. Take an oscillator or burster, repeat each member at several noise levels and plot the spread of a feature such as period or spikes per burst. Use a published model, state the seed and include the noise-free result.

## 2. Try a counter-based generator

This is a later investigation. The seeding fix stands on its own.

[Philox and Threefry](https://dl.acm.org/doi/10.1145/2063384.2063405) compute each number from a key and a counter. With the seed as the key, and the member, step and draw as the counter, a path would not depend on batches, chunks or outputs. We could also stop storing generator state for each member.

- **Why change?** The xoroshiro128+ authors call its state large enough only for [mild parallelism](https://prng.di.unimi.it/xoroshiro128plus.c). [JAX](https://docs.jax.dev/en/latest/jax.random.html) uses Threefry by default and [NumPy](https://numpy.org/doc/stable/reference/random/bit_generators/philox.html) offers Philox.
- **What can we reuse?** [PyOpenCL includes both](https://documen.tician.de/pyopencl/array.html) from the Random123 library, so there is nothing new to install. `philox4x32` built on an NVIDIA GPU and an Intel CPU and matched its [published test value](https://github.com/DEShawResearch/random123/blob/main/tests/kat_vectors). The 64-bit version that NumPy uses did not build with the default settings.

**Compare** time per step, private memory and build time on a GPU and a CPU, in single and double precision. Check the mean, variance, tails and correlations.

**Check replay** with a full ensemble, one selected member, reordered members, uneven batches and time chunks. Hold the model, starting state, step schedule, precision and device fixed.

**Watch for** the step number, which must continue across calls. Today the kernels also save a spare normal and the next step's noise. Four kernels load that state and three save it, so make the switch on the [shared loop](unified-solver.md).

## 3. Sample parameters

[SciPy](https://docs.scipy.org/doc/scipy/reference/stats.qmc.html) already provides Latin hypercube, Sobol and Halton designs. Start with an example that passes their rows to `set_ensemble()`. SciPy is optional for clODE today.

- Draw the whole design once, then split it into batches. Skipping Sobol points loses their balance.
- Keep the design's seed separate from the noise seed.
- Keep an ID for every row, including duplicates.

The MATLAB version also made grids, random clouds around a point and every plane through a base point. Those suit [Gridtool](applications.md#gridtool) and are easy to write with NumPy.

Add a helper to clODE if several studies repeat the same step, such as mapping names, ranges and log scales to parameter columns.

## 4. Keep noise through other changes

Replay also has to survive things that look unrelated to the generator. The same seed and member should give the same path when these change:

- **A settings edit between windows.** It [changes the noise path](../known-issues.md#editing-settings-between-noisy-windows-changes-the-noise-path) in `Simulator` and `FeatureSimulator` but not in `TrajectorySimulator`. All three should match an uninterrupted run, even after an edit that changes nothing.
- **An observer calibration.** [Warmup replays the state but not the first slope or the auxiliary history](../known-issues.md#stochastic-warmup-replays-state-but-not-history), so a noisy model's measurement depends on the calibration length.
- **A batch.** The member ID is the global C-order index, not the position in a batch. The seed and offset reproduce the path.

Test each against a run with no interruption. Keep a direct test of the [polar draw](../known-issues.md#polar-noise-can-draw-nan), which must reject a zero draw.
