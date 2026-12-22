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
| 4 | Iterative solver from explicit kernels | Planned |
| 5 | Post-processing and VTK output | Planned |
| 6 | Benchmark program and harness | Planned |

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
  memory; measure the trade-off in Phase 6.

### Phase 4: Iterative solver from explicit kernels

- Jacobi-preconditioned CG built on our own `spmv`, `dot`, `axpy` and `norm` over the raw CSR arrays, not
  `Eigen::ConjugateGradient`: these small kernels are what the OpenMP, MPI and CUDA versions replace.
- Matrix-free operator (element-by-element K·u) behind the same interface. It skips assembly and has higher
  arithmetic intensity, which makes it a good GPU comparison.
- `SimplicialLLT` stays as the reference solution for small sizes.
- Tests: CG agrees with the direct solver to the tolerance; matrix-free and CSR results agree.

### Phase 5: Post-processing and VTK output

- Element stresses and von Mises with the `soli8s` kernel.
- `.vtu` writer (binary or base64, hexahedra, nodal displacements, cell stresses) for ParaView, designed so it
  can write `.pvtu` pieces for MPI later.

### Phase 6: Benchmark program and harness

`bench/` directory, CMake option `CALFEM_BUILD_BENCHMARKS`.

- `cantilever3d --nx --ny --nz --solver {cg,mf,direct} --tol --repeat --vtk`
- Timing of each phase: mesh, pattern, element computation and assembly, BCs, solve, stresses, output. Timing
  stays in the program; the library never prints.
- JSON/CSV output: dofs, non-zeros, memory, CG iterations, time per phase, SpMV GB/s and GFLOP/s, dofs/s.
- Verification: tip deflection against beam theory, and a solution-norm checksum that parallel versions must
  reproduce.
- A `bench` preset (Release, `-O3 -march=native`, `EIGEN_DONT_PARALLELIZE` so the baseline is truly serial) and
  a small Python script for scaling plots.

## Parallel versions

| Stage | Element loop | Assembly | CG |
|---|---|---|---|
| OpenMP | `parallel for` | Element colouring (8 colours on a box) or atomics | SpMV row loop, reductions in `dot` |
| MPI | Slab or box partition of the structured mesh | Owned rows plus ghost nodes | Halo exchange in SpMV, `MPI_Allreduce` in `dot` |
| CUDA | One thread or warp per element | Atomics, or matrix-free | cuSPARSE or a custom SpMV, CG on the device |

Phases 2–4 decide how easy these stages are: array-based data layout, raw-array kernels and explicit vector
operations.
