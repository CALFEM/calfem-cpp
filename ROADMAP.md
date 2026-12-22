# Roadmap: CALFEM C++ as an HPC example

Goal: use CALFEM C++ to show how a scientific application is scaled up with OpenMP, MPI and CUDA. The starting
point is a serial benchmark that is fast, verifiable and built from small kernels, which the later
versions parallelise one at a time.

## Benchmark problem

A 3D linear elastic cantilever block, `nx × ny × nz` 8-node bricks (`soli8e`), clamped at x = 0 and loaded in
shear at the free end.

- One size parameter scales it from a laptop to a cluster: 100³ elements is about 3M dofs and 250M non-zeros.
- Beam theory gives a reference tip deflection, so every parallel version can be checked.
- It covers the classic HPC patterns: compute-bound element kernels, assembly with write conflicts, a
  memory-bound SpMV, and global reductions in CG.

The core library stays C++17 with no MPI or CUDA dependency. The building blocks (mesh, kernels, CSR, solvers)
go into the library; the benchmark program and its OpenMP, MPI and CUDA versions live in a separate tree.

## Serial baseline

| Phase | Content | Status |
|---|---|---|
| 1 | Structured 3D box mesh | Done |
| 2 | Allocation-free element kernels | Done |
| 3 | CSR assembly with a precomputed pattern | Done |
| 4 | Iterative solver from explicit kernels | Done |
| 5 | Post-processing and VTK output | Done |
| 6 | Benchmark program and harness | Done |

### Phase 1: Structured 3D box mesh (done)

`box_mesh(nx, ny, nz, lx, ly, lz, dofs_per_node)` in `calfem/structured_mesh.h`.

- Core library, no Gmsh (GPL) and no `CALFEM_WITH_MESH` needed.
- Returns `coords, edof, dofs, bdofs` like `create_mesh`, plus `topo` and face nodes. Face markers
  (`BoxFace`) work with `apply_bc_3d` and `apply_force_total_3d`.
- Numbering with z fastest and x slowest: small bandwidth for a long cantilever, and a slab partition along x
  gives contiguous ranges of nodes, dofs and elements for MPI.

### Phase 2: Allocation-free element kernels (done)

`kernels::soli8e` and `kernels::soli8s` in `calfem/kernels/soli8.h`.

- Header-only, plain arrays, fixed sizes. They never allocate, log or throw, and `CALFEM_HOST_DEVICE` lets
  them compile for CUDA/HIP.
- B is never formed; the kernel works from its non-zero pattern.
- `soli8e`/`soli8s` wrap the kernels, so the API and the calfem-python reference results are unchanged.

### Phase 3: CSR assembly with a precomputed pattern (done)

`calfem/csr.h`.

- `csr_pattern(edof)` builds the structure once. Row pointers are 64-bit (the non-zero count passes 2³¹ at
  about 10M dofs), column indices zero-based `int`.
- `csr_assem` / `csr_add` add element matrices directly into the values, replacing the triplet list of
  `spassem` (576 triplets per brick).
- `csr_apply_bc` applies prescribed values in place, keeping the diagonal so the matrix stays symmetric at its
  original scale (important for CG). `csr_reactions` gives the reaction forces, `csr_to_sparse` converts to
  Eigen for checking.

Open points:

- Element matrices are symmetric only to rounding. Computing one triangle and mirroring it would make them
  exactly symmetric and halve the kernel's arithmetic.
- `csr_add` locates entries by binary search. A precomputed element-to-value map is faster but uses much more
  memory. Measured in Phase 6 (`--assembly map`): it halves the element loop but costs more to build than it
  saves, and 4.6 kB per element, so it only pays off when the matrix is assembled repeatedly.

### Phase 4: Iterative solver from explicit kernels (done)

`calfem/iterative.h`, kernels `soli8_apply` and `soli8_diag` in `calfem/kernels/soli8.h`.

- `pcg` (Jacobi-preconditioned CG, or plain CG) built on our own `spmv`, `dot`, `norm`, `axpy`, `xpby` and
  `vmul` over raw arrays, not `Eigen::ConjugateGradient`: these small kernels are what the OpenMP, MPI and
  CUDA versions replace. The raw-array form returns `CgResult` (iterations, relative residual, converged,
  breakdown) without throwing; the `ColVec` form throws `SolverError`.
- `LinearOperator` interface (`size`, `apply`, `diagonal`) with two implementations: `CsrOperator` (assembled,
  BCs from `csr_apply_bc`) and `Soli8Operator` (matrix-free). `Soli8Operator` keeps only coordinates,
  topology and edof, and recomputes K·u element by element with `soli8_apply` (B u, D B u, Bᵀ D B u at each
  Gauss point, no 24 × 24 matrix). Its `apply_bc`/`reactions` give the same constrained system as
  `csr_apply_bc`/`csr_reactions`.
- `SimplicialLLT` (`spsolveq`) stays as the reference solution for small sizes.
- Tests: CG agrees with the direct solver (with and without Jacobi); the matrix-free operator, diagonal,
  modified load, solution and reactions agree with the assembled CSR matrix for ir = 1, 2, 3; the kernels
  agree with Ke·u and diag(Ke) from `soli8e`.

Open points:

- The matrix-free scatter `y[dofs] += ye` has the same write conflicts as assembly: the OpenMP version needs
  element colouring or atomics there as well.
- `Soli8Operator` assumes one material and a Gauss rule shared by all elements. Per-element D (or a material
  index) is easy to add when needed.
- On a structured box all elements are identical, so a single Ke would make matrix-free very cheap. That is
  deliberately not exploited: the benchmark should behave like a general mesh.
- CG stops on the recursively updated residual. The benchmark reports the true residual ‖b − A x‖ / ‖b‖ as
  well (Phase 6).

### Phase 5: Post-processing and VTK output (done)

`calfem/postprocess.h`, `calfem/vtk.h`, kernel `von_mises` in `calfem/kernels/stress.h`.

- `soli8_stresses(mesh, D, ir, a)` returns per element the mean of the Gauss point stresses (`soli8s` kernel)
  and its von Mises stress, in one element loop over flat arrays (shared with `Soli8Operator` through
  `detail/soli8_mesh.h`). `nodal_values(dofs, a)` gives displacements per node.
- `write_vtu(filename, grid, format)` writes an unstructured grid (`VtkGrid`: points, 1-based cells, point and
  cell fields with optional component names) as ASCII, inline base64 or appended raw binary (default).
  Float64 data, Int64 connectivity and offsets, `header_type="UInt64"`, so sizes beyond 2³¹ work. Cell type
  from the nodes per cell (hexahedra, quads, triangles, tetrahedra, lines, quadratic quad/triangle) or set
  explicitly; CALFEM node orders are VTK's.
- `write_pvtu(filename, pieces, grid)` writes the parallel file listing one `.vtu` per process.
- Tests: stresses agree with `soli8s` and `effmises` element by element, uniform tension gives the exact
  stress and lateral contraction; the `.vtu` files are read back in all three formats and compared value by
  value. Checked once by hand with ParaView 6.2 (all formats and a two-piece `.pvtu` read with identical
  values, component names shown).

Open points:

- Stresses are element averages. Nodal (averaged) stresses are left to ParaView (Cell Data to Point Data).
- No compression (zlib) in the writer: appended raw is the fastest to write, which matters more here.
- For MPI each piece should contain only its local points (renumbered), with ghost cells marked if needed.
  The writer already takes any point/cell subset; the renumbering belongs with the partitioning.

### Phase 6: Benchmark program and harness (done)

`bench/` (option `CALFEM_BUILD_BENCHMARKS`, on in all presets; see `bench/README.md`).

- `cantilever3d --size N | --nx --ny --nz, --solver cg,mf,direct, --assembly search|map, --tol, --repeat,
  --vtk, --json, --csv`. Several solvers in one run are compared by checksum (exit status 3 if they differ).
- Every phase is timed in the program (mesh, pattern, map, assembly, bc, solve, stresses, output), minimum and
  mean over `--repeat`. The operator kernel is timed separately for GFLOP/s and GB/s.
- JSON or CSV records with flat columns: sizes, non-zeros, operator and map bytes, peak RSS, iterations,
  recursive and true residual, phase times, dofs/s, kernel throughput, verification values.
- Verification: tip deflection against beam theory with shear deformation, true residual, and the checksums
  `‖a‖₂` and `Σ a` that the parallel versions must reproduce.
- `bench` / `bench-novcpkg` presets (Release, `CALFEM_NATIVE_ARCH`: `-march=native` or `-mcpu=native`, no
  tests or examples, `bin/bench/`); `EIGEN_DONT_PARALLELIZE` on the benchmark. `common.h` holds the
  command line, timing, memory and JSON/CSV helpers for all benchmark programs.
- `run_scaling.sh` (size sweep, one process per solver and size) and `plot_scaling.py` (phase times,
  iterations, kernel throughput and memory against dofs).
- Two CTest smoke tests: all three solvers agree on a small mesh, and map assembly matches.

Serial baseline, `--size 20` (200 × 20 × 20 bricks, 266k dofs, 20M non-zeros), one core of an AMD EPYC 7413,
GCC 15 `-O3 -march=native`:

| | cg (CSR) | mf (matrix-free) |
|---|---|---|
| assembly / setup | 0.54 s (0.26 s with map, plus 0.37 s to build it) | 0.05 s |
| solve (≈ 800 iterations) | 11.3 s | 51.7 s |
| kernel | SpMV 12.6 ms, 3.2 GFLOP/s, 19.6 GB/s | 63 ms, 8.0 GFLOP/s |
| operator memory | 244 MB (+ 368 MB map) | 15 MB |
| tip deflection / beam theory | 0.9915 | 0.9915 |

SpMV runs at the memory bandwidth of one core; the matrix-free product does 13 times the arithmetic with 16
times less memory, which is the trade-off the GPU stage explores. The CG iteration count grows with the size
(Jacobi does not fix the conditioning), so solve time grows faster than the dof count.

Open points:

- Peak RSS is per process; compare memory with one solver per run (`run_scaling.sh` does).
- Stronger preconditioners (e.g. multigrid) are out of scope: the iteration count is part of the benchmark.

## Parallel versions

| Stage | Element loop | Assembly | CG |
|---|---|---|---|
| OpenMP | `parallel for` | Element colouring (8 colours on a box) or atomics | SpMV row loop, reductions in `dot` |
| MPI | Slab or box partition of the structured mesh | Owned rows plus ghost nodes | Halo exchange in SpMV, `MPI_Allreduce` in `dot` |
| CUDA | One thread or warp per element | Atomics, or matrix-free | cuSPARSE or a custom SpMV, CG on the device |

Phases 2–4 decide how easy these stages are: array-based data layout, raw-array kernels and explicit vector
operations.
