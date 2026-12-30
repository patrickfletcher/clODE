# OpenCL memory and execution

A grid index identifies a member. A device offset locates one field of that member. Check both mappings when changing a transfer.

## Member indexing and device layout

The [IVP](../../clode/problem/ivp.py) flattens each named input grid into a column of member values in NumPy C index order, regardless of the source array's strides. For shape `(ny, nx)`, member `i = iy * nx + ix`. Thus a 2 × 3 grid holds member IDs `[[0, 1, 2], [3, 4, 5]]`. Explicit input matrices already have a row per member.

For diagnostics, the default shape is `(1,)`. With `N > 1` members a named input retains its grid shape, including singleton axes. Repeats and explicit matrices use `(N, 1)`. If both variables and parameters vary, the variable input determines the shape. Use matching grids to keep their coordinates identical.

The [OpenCL buffers](../../clode/_opencl/buffers.py) and [kernels](../../clode/kernels/trajectory.cl) use that same member ID. In the table, `W` is the number of components in a row or sample, `j` indexes those components and `s` is the sample slot. Offsets count elements. Neighboring work-items access neighboring values of the same component, allowing coalesced access.

| Buffer | Device offset | Python interpretation |
| --- | --- | --- |
| State, parameters, feature columns | `j * N + i` | Pack or unpack `(N, W)` with `order="F"`. Each row is one member. |
| Trajectory state, slope, auxiliary | `(s * W + j) * N + i` | Unpack `(N, W, slots)` with `order="F"`. Times use `s * N + i`. Slice by each member's count. |
| Status, accepted steps, final time, last accepted width, next step size | `i` in each separate buffer | Each download is already a member vector. Restore the IVP grid with `order="C"`. |

For example, [feature readback](../../clode/simulation/features.py) unpacks the matrix in Fortran order. [Named feature access](../../clode/simulation/results.py) then reshapes one column to the grid in C order. The [diagnostic getters](../../clode/simulation/base.py) take only the second step. Using Fortran order for that step would put member 2 at grid index `[0, 1]` instead of member 1.

Status uses `int32`, step count uses `uint64` and real buffers use solver precision, widened to `float64` on readback. A Python record could group these separate arrays. A device array of structs would instead put one record at index `i`. Check [field offsets and record stride](#structs-and-execution-changes), remeasure access costs and reshape the record vector in C order.

Keep the [packing test](../../test/test_opencl_buffers.py) and [grid regressions](../../test/test_simulation_contracts.py) complementary. A nonsquare grid with different stop reasons and step sizes exposes permutations that identical members hide.

## Output validity and readback

For each buffer, identify which solve produced it and which elements that solve defined. Allocation size only bounds the addresses available. Reused storage can contain plausible values from an older solve.

| Output | What makes it safe to consume |
| --- | --- |
| Final state, time and step diagnostics | Each solve kernel writes a result for every member, including on early exits. Read it only while the executor has a current result. |
| Trajectory times, states, slopes and auxiliaries | [The kernel](../../clode/kernels/trajectory.cl) writes slots `0 <= slot < nStored[member]`. Validate all counts against capacity before downloading any field. Skip a field of width zero even when the kernel argument needs a placeholder buffer. |
| Observer feature table | Each observer's `finalizeFeatures` must write every declared column for every member, including unused event records. [Initialization](../../clode/_opencl/executors.py) clears persistent observer state. It preserves the separate feature table and the validity of both eager and deferred reads. Event count alone cannot tell which secondary records are present. |

For counts `[2, 4]` and capacity 8, [BufferManager](../../clode/_opencl/buffers.py) copies four slots in device precision. The device order is slot, component, member, with member varying fastest. Slots 2 and 3 of the first member are gaps inside that contiguous transfer. Clear only those gaps **before** converting to float64. The [simulator](../../clode/simulation/trajectory.py) returns two and four samples respectively.

Converting an unwritten float32 signaling NaN can warn or raise under strict NumPy settings. Slicing afterward is too late. Preserve nonfinite values and diagnostics within saved samples. Avoid blanket warning filters, value-based padding detection and clearing a whole device allocation on every solve.

When changing the transfer layout, [prefill outputs](../../test/kernel_components/test_trajectory_storage.py) with a recognizable bit pattern, exercise unequal lengths and missing fields, and compare each saved value with the device data. Test deferred fetches and reuse as well as a fresh allocation. For a new dense observer schema, check every column after a solve with no events. A guard region beyond capacity checks excess writes independently of these read tests.

## Structs and execution changes

[Host-populated structs](../../clode/_opencl/structs.py) use PyOpenCL's `match_dtype_to_c_struct`. Verify field types, offsets, alignment, padding and record stride on each device. [Packing tests](../../test/test_opencl_structs.py) and the [runtime probe](../../tools/probe_opencl_runtime.py) check the boundary.

[Observer state](../../clode/_opencl/observer_metadata.py) is opaque storage on the host. Equal total sizes alone cannot establish compatible field order. With retained events, five kernels place event arrays after the history while the host descriptor appends them later: both threshold detectors, both Schmitt detectors and the neighborhood return, including the [normalized Schmitt kernel](../../clode/kernels/observers/observer_normalized_schmitt_trigger.clh). The [mismatch is harmless today](../known-issues.md#struct-order) because the host treats the state as opaque. Verify offsets before exposing individual fields, and turn that comparison into a test. Check zero auxiliary variables separately from zero event slots.

**Addressing and limits.** Three of the solve kernels (`transient`, `features` and `initializeObserver`) compute member offsets with signed `int`, the observers' `finalizeFeatures` use a signed `ix * nPts + i`, and only trajectory uses `size_t`. At 65,536 members, column 32,768 starts at 2³¹ elements. This is read from the code. No allocation that large was run. Every loop declares its parameter array `p[N_PAR]`, even for a model with no parameters, and passes ensemble parameters as `__constant`. A 262,152-byte parameter buffer ran on NVIDIA, which reports a 65,536-byte limit, and Intel's reported limit of 131,072 was also exceeded without error (0.10.0). That is not portable. Use `__global const` for large tables, a one-element placeholder for none, and test just past the limit on a strict implementation.

**Contexts and kernels.** Each simulator creates its own `cl.Context`, so programs, buffers and queues are never shared. The program cache stores mutable kernel objects, and an executor sets arguments and enqueues in separate steps. Two callers sharing a runtime could therefore interleave. That is suspected, not run. Give each executor its own handles if contexts are ever shared. See [sharing programs](../plans/kernels.md#sharing-programs-between-simulators).

**Trace validity.** Public trace validity depends on the simulator cache until executor reset clears the executor's own flag. See the [known issue](../known-issues.md#a-trace-stays-readable-at-executor-level-after-set_tspan).

For build problems capture the device, driver, effective source, options and [build log](../../clode/_opencl/program_cache.py). Measure compilation separately from steady-state execution. For allocation or transfer changes, measure reuse, peak bytes and end-to-end cost while retaining the same storage checks.
