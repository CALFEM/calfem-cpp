# CALFEM C++ HPC benchmark

`cantilever3d` is the serial baseline of the benchmark described in [ROADMAP.md](../ROADMAP.md): a linear elastic
block of `nx × ny × nz` 8-node bricks, clamped at x = 0 and loaded in −z at the free end. The OpenMP, MPI and
CUDA versions will be separate programs in this directory that solve the same problem and write the same
result columns.

## Build

```bash
cmake --preset bench && cmake --build --preset bench        # or bench-novcpkg
```

The `bench` presets build in Release with `-march=native` (`CALFEM_NATIVE_ARCH`), without tests and examples,
into `bin/bench/`. The other presets also build `cantilever3d` (`CALFEM_BUILD_BENCHMARKS`) and run two small
smoke tests with `ctest`.

## Run

```bash
bin/bench/cantilever3d --size 20                     # 200 x 20 x 20 bricks, 266k dofs, CG
bin/bench/cantilever3d --size 20 --solver cg,mf      # assembled and matrix-free CG, results compared
bin/bench/cantilever3d --nx 100 --ny 10 --nz 10 --solver direct
bin/bench/cantilever3d --size 10 --vtk cantilever    # writes cantilever_cg.vtu for ParaView
bin/bench/cantilever3d --help
```

| Option | Meaning |
|---|---|
| `--size N` | `nx = 10N`, `ny = nz = N` on the default 10 × 1 × 1 block (cubic elements). About `3 (10N+1)(N+1)²` dofs |
| `--nx`, `--ny`, `--nz`, `--lx`, `--ly`, `--lz` | mesh and block size |
| `--solver` | `cg` (CSR + Jacobi CG), `mf` (matrix-free Jacobi CG), `direct` (SimplicialLLT), or a list `cg,mf,direct` |
| `--assembly` | `search` (`csr_add`, binary search per row) or `map` (precomputed position of every element entry) |
| `--tol`, `--max-iter`, `--no-precondition` | CG settings |
| `--repeat R` | run everything R times; reported times are the minimum (and mean) |
| `--kernel-time T` | seconds spent timing the operator kernel alone |
| `--json FILE`, `--csv FILE` | write the results (the CSV is appended to, with a header for a new file) |
| `--quiet` | no output (errors only) |

The exit status is 0 on success, 1 for an error, 2 if CG did not converge, and 3 if several solvers were given
and their checksums differ by more than `--compare-rtol` (default 1e-6).

The direct solver is only meant for small sizes: its fill-in grows quickly (`--size 10` is about 37k dofs).

## What is measured

| Phase | cg, direct | mf |
|---|---|---|
| `mesh` | `box_mesh` | same |
| `pattern` | `csr_pattern` | – |
| `map` | element-to-value map (`--assembly map`) | – |
| `assembly` | element loop: `kernels::soli8e`, `csr_add` or the map | `Soli8Operator` setup (diagonal) |
| `bc` | loads, `csr_apply_bc` | loads, `Soli8Operator::apply_bc` |
| `solve` | `pcg` / SimplicialLLT | `pcg` |
| `stresses` | `soli8_stresses` | same |
| `output` | `write_vtu` (`--vtk`) | same |

After the runs the operator kernel is timed on its own: CSR SpMV (`2 nnz` flops; bytes counted with ideal reuse
of `x`) or the matrix-free product (`kernels::soli8_apply`, about 6370 flops per element with 2 × 2 × 2 Gauss
points, counted from the kernel). GB/s for the matrix-free product counts only the mesh data and vectors, so it
is low by design: the kernel is compute-bound.

`operator_bytes` is the storage of the operator (CSR arrays, or coordinates, topology, element dofs and
diagonal); `map_bytes` the element-to-value map. `peak_rss_bytes` is the peak of the whole process, so with
several solvers in one run it includes the earlier ones: run one solver per process to compare memory
(`run_scaling.sh` does).

## Verification

- `tip_deflection`: the mean −u_z of the free end, against beam theory with shear deformation
  (`P L³ / 3EI + P L / κGA`, κ = 5/6) in `beam_theory`. The ratio approaches 1 as the mesh is refined
  (0.99 at `--size 20`); the bricks are too stiff in bending on coarse meshes.
- `true_residual`: `‖f − K a‖ / ‖f‖`, recomputed after the solve. CG stops on its recursively updated
  residual, which can drift below the true one at very tight tolerances.
- `checksum_norm` (`‖a‖₂`) and `checksum_sum` (`Σ a`), with all digits. A parallel version must reproduce the
  serial checksum of the same solver to about the CG tolerance; only the order of the floating point
  operations differs.

## Scaling studies

```bash
bench/run_scaling.sh                          # sizes 2 4 6 8 10 14 20, solvers cg and mf -> scaling.csv
SOLVERS="cg mf direct" bench/run_scaling.sh 2 4 6 8
python3 bench/plot_scaling.py scaling.csv     # scaling.png (needs matplotlib)
```

`plot_scaling.py` draws the time of the main phases, the CG iterations, the kernel throughput and the memory
against the number of dofs, one line per `version`/`solver`/`assembly`. Several CSV files (e.g. serial and
OpenMP) can be given at once.

## Writing a parallel version

Keep the problem, the output columns and the checksums identical, set `version` (e.g. `openmp`, `mpi`,
`cuda`), and replace the kernels one at a time:

- the element loops (assembly, `Soli8Operator` product, stresses): parallel over elements; the scatter into
  the global arrays conflicts between elements sharing nodes (colouring or atomics);
- `spmv`, `dot`, `axpy`, `xpby`, `vmul` in `calfem/iterative.cpp`: the CG building blocks;
- for MPI, a partition of the box along x (contiguous nodes, dofs and elements), halo exchange before `spmv`
  and `MPI_Allreduce` in `dot`, and one `.vtu` piece per process with `write_pvtu`.

`common.h` has the command line, timer, memory and JSON/CSV helpers for all programs.
