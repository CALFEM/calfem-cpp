//
// Iterative solvers: vector kernels, CSR and matrix-free operators, preconditioned CG
//

#include <calfem/calfem.h>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <stdexcept>

using namespace calfem;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

// Cantilever block clamped at x = 0 with a prescribed settlement in z at x = lx and loads in y
struct Cantilever {
    BoxMesh mesh;
    Matrix D;
    int ndofs = 0;
    IntColVec bc;
    ColVec bcVal;
    ColVec f;
};

Cantilever cantilever(int nx, int ny, int nz, double settlement = -1e-4)
{
    Cantilever c;
    c.mesh = box_mesh(nx, ny, nz, 2.0, 0.3, 0.2);
    c.D = hooke(4, 210e9, 0.3);
    c.ndofs = static_cast<int>(c.mesh.dofs.size());

    std::tie(c.bc, c.bcVal) = apply_bc_3d(c.mesh.bdofs, IntColVec(), ColVec(), BoxFaceX0);
    if (settlement != 0.0)
        std::tie(c.bc, c.bcVal) = apply_bc_3d(c.mesh.bdofs, c.bc, c.bcVal, BoxFaceX1, settlement, 3);

    c.f = ColVec::Zero(c.ndofs);
    apply_force_total_3d(c.mesh.bdofs, c.f, BoxFaceX1, 5e3, 2);
    c.f(10) += 1e3; // a load on a prescribed dof (x = 0), which goes to the reactions
    return c;
}

CsrMatrix assemble(const Cantilever &c, int ir = 2)
{
    const BoxMesh &m = c.mesh;
    CsrMatrix K = csr_pattern(m.edof, c.ndofs);
    RowVec ex(8), ey(8), ez(8), ep(1);
    ep << ir;
    for (Eigen::Index e = 0; e < m.edof.rows(); e++)
    {
        for (int a = 0; a < 8; a++)
        {
            auto n = m.topo(e, a) - 1;
            ex(a) = m.coords(n, 0);
            ey(a) = m.coords(n, 1);
            ez(a) = m.coords(n, 2);
        }
        csr_assem(m.edof.row(e), K, soli8e(ex, ey, ez, ep, c.D));
    }
    return K;
}

double maxAbs(const ColVec &v)
{
    return v.cwiseAbs().maxCoeff();
}

ColVec testVector(Eigen::Index n)
{
    ColVec x(n);
    for (Eigen::Index i = 0; i < n; i++)
        x(i) = std::sin(0.37 * static_cast<double>(i) + 0.1) * 1e-3;
    return x;
}

} // namespace

TEST_CASE("Vector kernels: dot, norm, axpy, xpby, vmul and spmv", "[iterative]")
{
    ColVec x = ColVec::LinSpaced(7, -1.0, 2.0), y = ColVec::LinSpaced(7, 3.0, 0.5), d = ColVec::LinSpaced(7, 1.0, 4.0);

    CHECK_THAT(dot(7, x.data(), y.data()), WithinRel(x.dot(y), 1e-15));
    CHECK_THAT(norm(7, x.data()), WithinRel(x.norm(), 1e-15));

    ColVec z = y;
    axpy(7, 2.5, x.data(), z.data());
    CHECK(maxAbs(z - (y + 2.5 * x)) < 1e-15);

    z = y;
    xpby(7, x.data(), -0.5, z.data());
    CHECK(maxAbs(z - (x - 0.5 * y)) < 1e-15);

    z = x;
    vmul(7, d.data(), z.data(), z.data()); // in place
    CHECK(maxAbs(z - d.cwiseProduct(x)) < 1e-15);

    Cantilever c = cantilever(3, 2, 2);
    CsrMatrix K = assemble(c);
    ColVec u = testVector(c.ndofs), Ku(c.ndofs);
    spmv(K, u.data(), Ku.data());
    ColVec ref = csr_to_sparse(K) * u;
    CHECK(maxAbs(Ku - ref) < 1e-12 * maxAbs(ref));
}

TEST_CASE("pcg: CSR system agrees with the direct solver", "[iterative]")
{
    Cantilever c = cantilever(8, 2, 2);
    CsrMatrix K = assemble(c);

    auto [aRef, QRef] = spsolveq(csr_to_sparse(K), c.f, c.bc, c.bcVal);

    ColVec fsys = c.f;
    CsrPrescribed prescribed = csr_apply_bc(K, fsys, c.bc, c.bcVal);

    for (bool precondition : {true, false})
    {
        CgOptions options;
        options.tol = 1e-12;
        options.precondition = precondition;
        auto [a, info] = pcg(K, fsys, options);

        CHECK(info.converged);
        CHECK_FALSE(info.breakdown);
        CHECK(info.residual <= 1e-12);
        CHECK(info.iterations > 0);
        CHECK(info.iterations <= c.ndofs);
        CHECK(maxAbs(a - aRef) < 1e-8 * maxAbs(aRef));

        for (Eigen::Index i = 0; i < c.bc.size(); i++)
            CHECK_THAT(a(c.bc(i) - 1), WithinAbs(c.bcVal(i), 1e-9 * 1e-4));

        ColVec Q = csr_reactions(prescribed, a);
        for (Eigen::Index i = 0; i < c.bc.size(); i++)
            CHECK(std::abs(Q(c.bc(i) - 1) - QRef(c.bc(i) - 1)) < 1e-6 * maxAbs(QRef));
    }

    // Jacobi needs fewer iterations than plain CG here
    CgOptions jacobi, plain;
    plain.precondition = false;
    auto [a1, i1] = pcg(K, fsys, jacobi);
    auto [a2, i2] = pcg(K, fsys, plain);
    CHECK(i1.iterations < i2.iterations);
}

TEST_CASE("Soli8Operator: same operator, load and reactions as the assembled CSR matrix", "[iterative]")
{
    Cantilever c = cantilever(5, 3, 2);

    for (int ir = 1; ir <= 3; ir++)
    {
        CAPTURE(ir);
        CsrMatrix K = assemble(c, ir);
        Soli8Operator op(c.mesh, c.D, ir);
        REQUIRE(op.size() == c.ndofs);
        REQUIRE(op.elements() == c.mesh.edof.rows());

        ColVec u = testVector(c.ndofs), y1(c.ndofs), y2(c.ndofs);
        double scale = maxAbs(csr_to_sparse(K) * u);

        // Unconstrained product and diagonal
        op.apply_unconstrained(u.data(), y1.data());
        spmv(K, u.data(), y2.data());
        CHECK(maxAbs(y1 - y2) < 1e-12 * scale);

        CsrOperator csrOp(K);
        ColVec d1(c.ndofs), d2(c.ndofs);
        op.diagonal(d1.data());
        csrOp.diagonal(d2.data());
        CHECK(maxAbs(d1 - d2) < 1e-12 * maxAbs(d2));

        // Constrained operator and modified load
        ColVec f1 = c.f, f2 = c.f;
        op.apply_bc(f1, c.bc, c.bcVal);
        CsrPrescribed prescribed = csr_apply_bc(K, f2, c.bc, c.bcVal);
        CHECK(maxAbs(f1 - f2) < 1e-12 * maxAbs(f2));

        op.apply(u.data(), y1.data());
        csrOp.apply(u.data(), y2.data());
        CHECK(maxAbs(y1 - y2) < 1e-12 * scale);
        op.diagonal(d1.data());
        csrOp.diagonal(d2.data());
        CHECK(maxAbs(d1 - d2) < 1e-12 * maxAbs(d2));

        // Solutions and reactions
        CgOptions options;
        options.tol = 1e-12;
        auto [a1, info1] = pcg(op, f1, options);
        auto [a2, info2] = pcg(K, f2, options);
        CHECK(maxAbs(a1 - a2) < 1e-9 * maxAbs(a2));
        CHECK(std::abs(info1.iterations - info2.iterations) <= 2);

        ColVec Q1 = op.reactions(a1, c.f), Q2 = csr_reactions(prescribed, a2);
        CHECK(maxAbs(Q1 - Q2) < 1e-6 * maxAbs(Q2));

        // Equilibrium in y: the reactions balance the applied loads (5e3 + 1e3)
        double sumY = 0.0;
        for (Eigen::Index n = 0; n < c.mesh.dofs.rows(); n++)
            sumY += Q1(c.mesh.dofs(n, 1) - 1);
        CHECK_THAT(sumY, WithinRel(-6e3, 1e-8));
    }
}

TEST_CASE("Soli8Operator: apply_bc replaces earlier constraints", "[iterative]")
{
    Cantilever c = cantilever(4, 2, 2, 0.0);
    Soli8Operator op(c.mesh, c.D);

    ColVec f1 = c.f;
    IntColVec other(3);
    other << 1, 2, 3;
    op.apply_bc(f1, other);

    ColVec f2 = c.f;
    op.apply_bc(f2, c.bc); // prescribed values zero
    auto [a, info] = pcg(op, f2);

    CsrMatrix K = assemble(c);
    auto [aRef, QRef] = spsolveq(csr_to_sparse(K), c.f, c.bc);
    CHECK(maxAbs(a - aRef) < 1e-6 * maxAbs(aRef));
}

TEST_CASE("pcg: zero load, start vector, iteration limit and breakdown", "[iterative]")
{
    Cantilever c = cantilever(6, 2, 2);
    CsrMatrix K = assemble(c);
    ColVec fsys = c.f;
    csr_apply_bc(K, fsys, c.bc, c.bcVal);
    CsrOperator op(K);

    // Zero right-hand side: x = 0 without iterating
    ColVec x = ColVec::Ones(c.ndofs);
    ColVec zero = ColVec::Zero(c.ndofs);
    CgResult info = pcg(op, zero.data(), x.data());
    CHECK(info.converged);
    CHECK(info.iterations == 0);
    CHECK(x.isZero());

    // Starting from the solution converges immediately
    auto [a, info1] = pcg(K, fsys);
    x = a;
    info = pcg(op, fsys.data(), x.data());
    CHECK(info.converged);
    CHECK(info.iterations <= 1);

    // Iteration limit: the raw form reports it, the value-returning form throws
    CgOptions few;
    few.max_iter = 3;
    x.setZero();
    info = pcg(op, fsys.data(), x.data(), few);
    CHECK_FALSE(info.converged);
    CHECK_FALSE(info.breakdown);
    CHECK(info.iterations == 3);
    CHECK(info.residual > few.tol);
    CHECK_THROWS_AS(pcg(K, fsys, few), SolverError);

    // Unsupported structure: no boundary conditions, K is singular (rigid body modes). With a
    // load that excites them CG breaks down or fails to converge.
    CsrMatrix Kfree = assemble(c);
    ColVec ones = ColVec::Ones(c.ndofs);
    CHECK_THROWS_AS(pcg(Kfree, ones), SolverError);

    // Indefinite diagonal
    CsrMatrix Kneg = Kfree;
    for (auto &v : Kneg.values)
        v = -v;
    x.setZero();
    info = pcg(CsrOperator(Kneg), fsys.data(), x.data());
    CHECK(info.breakdown);
    CHECK_FALSE(info.converged);

    // Wrong size
    CHECK_THROWS_AS(pcg(K, ColVec::Ones(3)), SolverError);
}

TEST_CASE("Soli8Operator: invalid input", "[iterative]")
{
    BoxMesh m = box_mesh(2, 1, 1, 1.0, 1.0, 1.0);
    Matrix D = hooke(4, 1.0, 0.3);
    int ndofs = static_cast<int>(m.dofs.size());

    CHECK_THROWS_AS(Soli8Operator(m, D, 4), std::invalid_argument);
    CHECK_THROWS_AS(Soli8Operator(m, Matrix::Identity(3, 3)), std::invalid_argument);
    CHECK_THROWS_AS(Soli8Operator(m.coords, m.topo, m.edof, D, 2, ndofs - 1), std::invalid_argument);
    CHECK_THROWS_AS(Soli8Operator(m.coords, m.topo.leftCols(4), m.edof, D), std::invalid_argument);
    CHECK_THROWS_AS(Soli8Operator(box_mesh(2, 1, 1, 1.0, 1.0, 1.0, 1), D), std::invalid_argument); // 1 dof per node

    // Inverted element (nodes in the wrong order)
    IntMatrix topo = m.topo;
    topo.row(0) = m.topo.row(0)(std::vector<Eigen::Index>{4, 5, 6, 7, 0, 1, 2, 3});
    CHECK_THROWS_AS(Soli8Operator(m.coords, topo, m.edof, D), std::invalid_argument);

    Soli8Operator op(m, D);
    ColVec f = ColVec::Zero(ndofs);
    IntColVec dup(2), outside(1);
    dup << 1, 1;
    outside << ndofs + 1;
    CHECK_THROWS_AS(op.apply_bc(f, dup), std::invalid_argument);
    CHECK_THROWS_AS(op.apply_bc(f, outside), std::invalid_argument);
    CHECK_THROWS_AS(op.apply_bc(f, dup.head(1), ColVec::Zero(2)), std::invalid_argument);
    ColVec wrongSize = ColVec::Zero(3);
    CHECK_THROWS_AS(op.apply_bc(wrongSize, dup.head(1)), std::invalid_argument);
    CHECK(f.isZero());
}
