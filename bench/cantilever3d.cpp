//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

// cantilever3d: serial baseline of the CALFEM HPC benchmark (see ROADMAP.md and bench/README.md).
//
// A linear elastic block of nx x ny x nz 8-node bricks, clamped at x = 0 and loaded in -z by a
// total force P spread over the nodes of the free end x = lx. Every phase is timed:
//
//   mesh       box_mesh
//   pattern    CSR sparsity pattern (csr_pattern)                       cg, direct
//   map        element-to-value map (--assembly map)                    cg, direct
//   assembly   element loop: kernels::soli8e and csr_add (or the map)    cg, direct
//              matrix-free operator setup (coordinates, diagonal)        mf
//   bc         boundary conditions and loads (csr_apply_bc / apply_bc)
//   solve      Jacobi-preconditioned CG (cg, mf) or SimplicialLLT (direct)
//   stresses   element stresses and von Mises (soli8_stresses)
//   output     VTK file (--vtk)
//
// After the runs the operator kernel (SpMV, or the matrix-free product) is timed on its own for
// GB/s and GFLOP/s. Verification: the tip deflection against beam theory (Euler-Bernoulli plus
// Timoshenko shear term), the true residual ||f - K a|| / ||f||, and the checksums ||a||_2 and
// sum(a) that the parallel versions must reproduce (to rounding when they run the same solver
// to the same tolerance).

#include "common.h"

#include <calfem/calfem.h>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <memory>

using namespace calfem;

namespace {

struct Config {
    int nx = 40, ny = 4, nz = 4;
    double lx = 10.0, ly = 1.0, lz = 1.0;
    double E = 210e9, nu = 0.3, P = 1e4;
    int ir = 2;
    std::string assembly = "search";
    CgOptions cg;
    int repeat = 1;
    double kernelTime = 0.5;
    std::string vtk;
    bool quiet = false;
};

// Everything one run produces; the last run is kept for the metrics
struct State {
    BoxMesh mesh;
    Matrix D;
    CsrMatrix K;
    std::unique_ptr<Soli8Operator> op;
    ColVec f, fsys, a;
    CgResult info;
    Matrix es;
    ColVec seff;
    std::int64_t mapBytes = 0;
};

// Floating point operations of one kernels::soli8_apply call, counted from the kernel source:
// per Gauss point about 426 for the shape function gradients, 144 for the strain, 79 for the
// stress and 144 for B^T sigma; plus the scatter.
double mfFlopsPerElement(int ir)
{
    return kernels::soli8_ngp(ir) * 793.0 + 24.0;
}

// Element loop of the assembly: Ke from the kernel, added with csr_add (binary search in each row)
// or through the precomputed positions of the element entries in K.values.
void assemble(State &s, const Config &c, const std::vector<std::int64_t> &map)
{
    const BoxMesh &m = s.mesh;
    double D[36];
    for (int r = 0; r < 6; r++)
        for (int k = 0; k < 6; k++)
            D[6 * r + k] = s.D(r, k);

    std::int64_t nel = m.topo.rows();
    for (std::int64_t e = 0; e < nel; e++)
    {
        double xe[24], Ke[576];
        int dofs[24];
        for (int a = 0; a < 8; a++)
        {
            auto n = m.topo(e, a) - 1;
            for (int k = 0; k < 3; k++)
                xe[3 * a + k] = m.coords(n, k);
        }
        for (int i = 0; i < 24; i++)
            dofs[i] = m.edof(e, i);

        kernels::soli8e(xe, D, c.ir, Ke);

        if (map.empty())
        {
            if (!csr_add(s.K, 24, dofs, Ke))
                throw std::runtime_error("assembly: entry missing from the pattern");
        }
        else
        {
            const std::int64_t *pos = &map[576 * e];
            for (int i = 0; i < 576; i++)
                s.K.values[pos[i]] += Ke[i];
        }
    }
}

std::vector<std::int64_t> buildMap(const State &s)
{
    const BoxMesh &m = s.mesh;
    std::int64_t nel = m.edof.rows();
    std::vector<std::int64_t> map(static_cast<std::size_t>(nel) * 576);
    for (std::int64_t e = 0; e < nel; e++)
        for (int i = 0; i < 24; i++)
            for (int j = 0; j < 24; j++)
                map[576 * e + 24 * i + j] = s.K.find(m.edof(e, i) - 1, m.edof(e, j) - 1);
    return map;
}

// One complete run of the pipeline with the given solver
State runOnce(const Config &c, const std::string &solver, bench::PhaseTimes &times)
{
    State s;
    bench::Timer total;
    bool assembled = solver != "mf";

    bench::Timer t;
    s.mesh = box_mesh(c.nx, c.ny, c.nz, c.lx, c.ly, c.lz);
    s.D = hooke(4, c.E, c.nu);
    int ndofs = static_cast<int>(s.mesh.dofs.size());
    times.add("mesh", t.seconds());

    std::vector<std::int64_t> map;
    t = bench::Timer();
    if (assembled)
        s.K = csr_pattern(s.mesh.edof, ndofs);
    times.add("pattern", t.seconds());

    t = bench::Timer();
    if (assembled && c.assembly == "map")
    {
        map = buildMap(s);
        s.mapBytes = static_cast<std::int64_t>(map.size() * sizeof(std::int64_t));
    }
    times.add("map", t.seconds());

    t = bench::Timer();
    if (assembled)
        assemble(s, c, map);
    else
        s.op = std::make_unique<Soli8Operator>(s.mesh, s.D, c.ir);
    times.add("assembly", t.seconds());
    map.clear();
    map.shrink_to_fit();

    t = bench::Timer();
    auto [bc, bcVal] = apply_bc_3d(s.mesh.bdofs, IntColVec(), ColVec(), BoxFaceX0);
    s.f = ColVec::Zero(ndofs);
    apply_force_total_3d(s.mesh.bdofs, s.f, BoxFaceX1, -c.P, 3);
    s.fsys = s.f;
    if (assembled)
        csr_apply_bc(s.K, s.fsys, bc, bcVal);
    else
        s.op->apply_bc(s.fsys, bc, bcVal);
    times.add("bc", t.seconds());

    t = bench::Timer();
    s.a = ColVec::Zero(ndofs);
    if (solver == "direct")
    {
        Eigen::SimplicialLLT<SpMatrix> llt(csr_to_sparse(s.K));
        if (llt.info() != Eigen::Success)
            throw std::runtime_error("direct: factorization failed");
        s.a = llt.solve(s.fsys);
        s.info.converged = true;
    }
    else if (solver == "cg")
        s.info = pcg(CsrOperator(s.K), s.fsys.data(), s.a.data(), c.cg);
    else
        s.info = pcg(*s.op, s.fsys.data(), s.a.data(), c.cg);
    times.add("solve", t.seconds());

    t = bench::Timer();
    std::tie(s.es, s.seff) = soli8_stresses(s.mesh, s.D, c.ir, s.a);
    times.add("stresses", t.seconds());

    t = bench::Timer();
    if (!c.vtk.empty())
    {
        VtkGrid grid{s.mesh.coords, s.mesh.topo};
        grid.point_data.push_back({"displacement", nodal_values(s.mesh.dofs, s.a)});
        grid.cell_data.push_back({"stress", s.es, {"xx", "yy", "zz", "xy", "xz", "yz"}});
        grid.cell_data.push_back({"von Mises", s.seff});
        write_vtu(c.vtk + "_" + solver + ".vtu", grid);
    }
    times.add("output", t.seconds());

    times.add("total", total.seconds());
    return s;
}

// Repeated applications of the operator for at least minSeconds (and at least 3)
double secondsPerApply(const LinearOperator &A, const ColVec &x, double minSeconds)
{
    ColVec y(x.size());
    A.apply(x.data(), y.data()); // warm-up
    int count = 0;
    bench::Timer t;
    do
    {
        A.apply(x.data(), y.data());
        count++;
    } while (count < 3 || t.seconds() < minSeconds);
    return t.seconds() / count;
}

struct Result {
    bench::Record record;
    bool converged = false;
    double checksum = 0.0;
};

Result runSolver(const Config &c, const std::string &solver)
{
    if (solver != "cg" && solver != "mf" && solver != "direct")
        throw std::invalid_argument("unknown solver '" + solver + "' (cg, mf or direct)");

    bench::PhaseTimes times;
    State s;
    for (int r = 0; r < c.repeat; r++)
        s = runOnce(c, solver, times);

    const BoxMesh &m = s.mesh;
    std::int64_t n = s.a.size(), nel = m.topo.rows(), nnodes = m.coords.rows();
    bool assembled = solver != "mf";

    // Operator: kernel timing, true residual
    std::unique_ptr<CsrOperator> csrOp;
    if (assembled)
        csrOp = std::make_unique<CsrOperator>(s.K);
    const LinearOperator &A = assembled ? static_cast<const LinearOperator &>(*csrOp) : *s.op;

    ColVec r(n);
    A.apply(s.a.data(), r.data());
    r = s.fsys - r;
    double trueResidual = r.norm() / s.fsys.norm();

    double tApply = secondsPerApply(A, s.a, c.kernelTime);
    double flops, bytes, operatorBytes;
    if (assembled)
    {
        // CSR SpMV: values and column indices once, row pointers, x read and y written (ideal caching)
        double nnz = static_cast<double>(s.K.nnz());
        flops = 2.0 * nnz;
        bytes = 12.0 * nnz + 8.0 * (n + 1) + 16.0 * n;
        operatorBytes = 12.0 * nnz + 8.0 * (n + 1);
    }
    else
    {
        // Matrix-free: coordinates, topology and element dofs, x read and y updated
        flops = mfFlopsPerElement(c.ir) * nel;
        bytes = 24.0 * nnodes + 32.0 * nel + 96.0 * nel + 24.0 * n;
        operatorBytes = 24.0 * nnodes + 32.0 * nel + 96.0 * nel + 9.0 * n; // + diagonal and BC flags
    }

    // Verification: mean tip deflection against beam theory
    double tip = 0.0;
    const auto &tipNodes = m.bnodes.at(BoxFaceX1);
    for (int node : tipNodes)
        tip -= s.a(m.dofs(node - 1, 2) - 1);
    tip /= static_cast<double>(tipNodes.size());

    double I = c.ly * c.lz * c.lz * c.lz / 12.0, area = c.ly * c.lz, G = c.E / (2.0 * (1.0 + c.nu));
    double beam = c.P * c.lx * c.lx * c.lx / (3.0 * c.E * I) + c.P * c.lx / (5.0 / 6.0 * G * area);

    bench::Record rec;
    rec.add("program", "cantilever3d");
    rec.add("version", "serial");
    rec.add("solver", solver);
    rec.add("assembly", assembled ? c.assembly : std::string("none"));
    rec.add("nx", c.nx);
    rec.add("ny", c.ny);
    rec.add("nz", c.nz);
    rec.add("ir", c.ir);
    rec.add("tol", c.cg.tol);
    rec.add("precondition", c.cg.precondition);
    rec.add("repeat", c.repeat);
    rec.add("nodes", nnodes);
    rec.add("elements", nel);
    rec.add("dofs", n);
    rec.add("nnz", assembled ? s.K.nnz() : std::int64_t(0));
    rec.add("operator_bytes", static_cast<std::int64_t>(operatorBytes));
    rec.add("map_bytes", s.mapBytes);
    rec.add("peak_rss_bytes", bench::peakRssBytes());
    rec.add("iterations", s.info.iterations);
    rec.add("converged", s.info.converged);
    rec.add("residual", s.info.residual);
    rec.add("true_residual", trueResidual);
    for (const std::string &phase : times.phases())
    {
        rec.add("time_" + phase, times.min(phase));
        rec.add("time_" + phase + "_mean", times.mean(phase));
    }
    rec.add("dofs_per_second", static_cast<double>(n) / times.min("total"));
    rec.add("kernel", assembled ? "spmv" : "soli8_apply");
    rec.add("kernel_seconds", tApply);
    rec.add("kernel_gflops", flops / tApply * 1e-9);
    rec.add("kernel_gbytes_per_second", bytes / tApply * 1e-9);
    rec.add("tip_deflection", tip);
    rec.add("beam_theory", beam);
    rec.add("beam_ratio", tip / beam);
    rec.addExact("checksum_norm", s.a.norm());
    rec.addExact("checksum_sum", s.a.sum());

    if (!c.quiet)
    {
        std::printf("\n%s: %d x %d x %d bricks, %lld dofs", solver.c_str(), c.nx, c.ny, c.nz,
                    static_cast<long long>(n));
        if (assembled)
            std::printf(", %lld non-zeros, assembly '%s'", static_cast<long long>(s.K.nnz()), c.assembly.c_str());
        std::printf("\n\n  %-10s %12s %12s\n", "phase", "min [s]", "mean [s]");
        for (const std::string &phase : times.phases())
            std::printf("  %-10s %12.4f %12.4f\n", phase.c_str(), times.min(phase), times.mean(phase));

        if (solver != "direct")
            std::printf("\n  CG: %d iterations, residual %.3e (true %.3e)%s\n", s.info.iterations, s.info.residual,
                        trueResidual, s.info.converged ? "" : "  NOT CONVERGED");
        else
            std::printf("\n  direct: true residual %.3e\n", trueResidual);
        std::printf("  %s: %.3f ms per apply, %.2f GFLOP/s, %.2f GB/s\n", assembled ? "spmv" : "soli8_apply",
                    tApply * 1e3, flops / tApply * 1e-9, bytes / tApply * 1e-9);
        std::printf("  memory: operator %.1f MB%s, peak RSS %.1f MB\n", operatorBytes / 1e6,
                    s.mapBytes ? (", map " + std::to_string(s.mapBytes / 1000000) + " MB").c_str() : "",
                    bench::peakRssBytes() / 1e6);
        std::printf("  tip deflection %.6e (beam theory %.6e, ratio %.4f)\n", tip, beam, tip / beam);
        std::printf("  checksum ||a|| = %.15e, sum(a) = %.15e\n", s.a.norm(), s.a.sum());
    }

    return {rec, s.info.converged, s.a.norm()};
}

} // namespace

int main(int argc, char **argv)
{
    bench::Args args;
    args.option("nx", "40", "elements along x (the beam axis)");
    args.option("ny", "4", "elements along y");
    args.option("nz", "4", "elements along z (load direction)");
    args.option("size", "0", "N > 0: nx = 10 N, ny = nz = N (cubic elements)");
    args.option("lx", "10", "length");
    args.option("ly", "1", "width");
    args.option("lz", "1", "height");
    args.option("solver", "cg", "cg, mf (matrix-free CG), direct, or a list such as cg,mf,direct");
    args.option("assembly", "search", "search (csr_add) or map (precomputed element-to-value map)");
    args.option("tol", "1e-8", "CG relative residual tolerance");
    args.option("max-iter", "0", "CG iteration limit (0: number of dofs)");
    args.flag("no-precondition", "plain CG instead of Jacobi-preconditioned CG");
    args.option("ir", "2", "Gauss points per direction (1, 2 or 3)");
    args.option("repeat", "1", "repeat the whole run; times are the minimum (and mean)");
    args.option("kernel-time", "0.5", "seconds to time the operator kernel");
    args.option("vtk", "", "write <prefix>_<solver>.vtu");
    args.option("json", "", "write the results to a JSON file");
    args.option("csv", "", "append the results to a CSV file");
    args.option("compare-rtol", "1e-6", "with several solvers: allowed relative difference of the checksums");
    args.flag("quiet", "no output except errors");

    try
    {
        if (!args.parse(argc, argv))
            return 0;

        Config c;
        c.nx = args.integer("nx");
        c.ny = args.integer("ny");
        c.nz = args.integer("nz");
        if (args.integer("size") > 0)
        {
            int n = args.integer("size");
            c.nx = 10 * n;
            c.ny = c.nz = n;
        }
        c.lx = args.real("lx");
        c.ly = args.real("ly");
        c.lz = args.real("lz");
        c.ir = args.integer("ir");
        c.assembly = args.str("assembly");
        if (c.assembly != "search" && c.assembly != "map")
            throw std::invalid_argument("--assembly must be search or map");
        c.cg.tol = args.real("tol");
        c.cg.max_iter = args.integer("max-iter");
        c.cg.precondition = !args.isSet("no-precondition");
        c.repeat = std::max(1, args.integer("repeat"));
        c.kernelTime = args.real("kernel-time");
        c.vtk = args.str("vtk");
        c.quiet = args.isSet("quiet");

        std::vector<std::string> solvers = bench::split(args.str("solver"));
        if (solvers.empty())
            throw std::invalid_argument("--solver is empty");

        std::vector<Result> results;
        for (const std::string &solver : solvers)
            results.push_back(runSolver(c, solver));

        std::vector<bench::Record> records;
        for (const Result &r : results)
            records.push_back(r.record);
        if (!args.str("json").empty())
            bench::writeJson(args.str("json"), records);
        if (!args.str("csv").empty())
            bench::appendCsv(args.str("csv"), records);

        // Exit status: 2 if a CG run did not converge, 3 if several solvers disagree
        int status = 0;
        for (std::size_t i = 0; i < results.size(); i++)
            if (!results[i].converged)
            {
                std::fprintf(stderr, "cantilever3d: %s did not converge\n", solvers[i].c_str());
                status = 2;
            }
        double rtol = args.real("compare-rtol");
        for (std::size_t i = 1; i < results.size() && status == 0; i++)
        {
            double ref = results[0].checksum, diff = std::abs(results[i].checksum - ref) / std::abs(ref);
            if (!(diff <= rtol))
            {
                std::fprintf(stderr, "cantilever3d: checksums of %s and %s differ by %.3e (allowed %.1e)\n",
                             solvers[0].c_str(), solvers[i].c_str(), diff, rtol);
                status = 3;
            }
            else if (!c.quiet)
                std::printf("\n%s and %s agree: checksums differ by %.3e\n", solvers[0].c_str(),
                            solvers[i].c_str(), diff);
        }
        return status;
    }
    catch (const std::exception &e)
    {
        std::fprintf(stderr, "cantilever3d: %s\n", e.what());
        return 1;
    }
}
