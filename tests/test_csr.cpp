//
// CSR matrices with a precomputed pattern: pattern, assembly, boundary conditions
//

#include <calfem/calfem.h>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <stdexcept>

using namespace calfem;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

struct Problem {
    BoxMesh mesh;
    Matrix D;
    RowVec ep;
};

Problem cantilever(int nx, int ny, int nz)
{
    Problem p{box_mesh(nx, ny, nz, 2.0, 0.3, 0.2), hooke(4, 210e9, 0.3), RowVec::Constant(1, 2.0)};
    return p;
}

Matrix elementStiffness(const Problem &p, Eigen::Index e)
{
    RowVec ex(8), ey(8), ez(8);
    for (int a = 0; a < 8; a++)
    {
        auto n = p.mesh.topo(e, a) - 1;
        ex(a) = p.mesh.coords(n, 0);
        ey(a) = p.mesh.coords(n, 1);
        ez(a) = p.mesh.coords(n, 2);
    }
    return soli8e(ex, ey, ez, p.ep, p.D);
}

double maxAbs(const SpMatrix &A)
{
    double m = 0.0;
    for (Eigen::Index k = 0; k < A.outerSize(); k++)
        for (SpMatrix::InnerIterator it(A, k); it; ++it)
            m = std::max(m, std::abs(it.value()));
    return m;
}

} // namespace

TEST_CASE("csr_pattern: structure of a box mesh", "[csr]")
{
    BoxMesh m = box_mesh(3, 2, 2, 1.0, 1.0, 1.0);
    int ndofs = static_cast<int>(m.dofs.size());
    CsrMatrix K = csr_pattern(m.edof);

    REQUIRE(K.rows == ndofs);
    REQUIRE(K.cols == ndofs);
    REQUIRE(K.row_ptr.size() == static_cast<std::size_t>(ndofs) + 1);
    REQUIRE(K.values.size() == K.col_idx.size());

    // A node couples with the nodes of its neighbouring elements: (i, j, k) has
    // ni * nj * nk node neighbours (itself included) with ni = 2 at the ends, 3 inside.
    auto span = [](int i, int n) { return (i == 0 || i == n) ? 2 : 3; };
    std::int64_t expected = 0;
    for (int i = 0; i <= 3; i++)
        for (int j = 0; j <= 2; j++)
            for (int k = 0; k <= 2; k++)
                expected += 9 * span(i, 3) * span(j, 2) * span(k, 2);
    CHECK(K.nnz() == expected);

    // Sorted rows with their diagonal, symmetric structure
    for (std::int64_t r = 0; r < K.rows; r++)
    {
        CHECK(K.find(r, static_cast<int>(r)) >= 0);
        for (auto k = K.row_ptr[r]; k < K.row_ptr[r + 1]; k++)
        {
            if (k > K.row_ptr[r])
                CHECK(K.col_idx[k - 1] < K.col_idx[k]);
            CHECK(K.find(K.col_idx[k], static_cast<int>(r)) >= 0);
        }
    }

    // ndofs larger than the largest dof: empty rows at the end
    CsrMatrix K2 = csr_pattern(m.edof, ndofs + 3);
    CHECK(K2.rows == ndofs + 3);
    CHECK(K2.nnz() == K.nnz());

    CHECK_THROWS_AS(csr_pattern(m.edof, ndofs - 1), std::invalid_argument);
}

TEST_CASE("csr_assem: same matrix as spassem", "[csr]")
{
    Problem p = cantilever(4, 2, 2);
    int ndofs = static_cast<int>(p.mesh.dofs.size());

    CsrMatrix K = csr_pattern(p.mesh.edof, ndofs);
    TripletList triplets;
    ColVec f = ColVec::Zero(ndofs), fRef = ColVec::Zero(ndofs);
    ColVec fe = ColVec::LinSpaced(24, 1.0, 24.0);

    for (Eigen::Index e = 0; e < p.mesh.edof.rows(); e++)
    {
        Matrix Ke = elementStiffness(p, e);
        csr_assem(p.mesh.edof.row(e), K, Ke, f, fe);
        spassem(p.mesh.edof.row(e), triplets, Ke, fRef, fe);
    }

    SpMatrix Kref(ndofs, ndofs);
    Kref.setFromTriplets(triplets.begin(), triplets.end());

    CHECK(maxAbs(csr_to_sparse(K) - Kref) < 1e-12 * maxAbs(Kref));
    CHECK((f - fRef).cwiseAbs().maxCoeff() == 0.0);

    // Raw form with a row-major element matrix
    CsrMatrix K2 = csr_pattern(p.mesh.edof, ndofs);
    for (Eigen::Index e = 0; e < p.mesh.edof.rows(); e++)
    {
        Eigen::Matrix<double, 24, 24, Eigen::RowMajor> Ke = elementStiffness(p, e);
        int dofs[24];
        for (int i = 0; i < 24; i++)
            dofs[i] = p.mesh.edof(e, i);
        REQUIRE(csr_add(K2, 24, dofs, Ke.data()));
    }
    CHECK(K2.values == K.values);
}

TEST_CASE("csr_assem: entries outside the pattern", "[csr]")
{
    IntMatrix edof(2, 2);
    edof << 1, 2, //
        2, 3;
    CsrMatrix K = csr_pattern(edof);
    CHECK(K.nnz() == 7);

    IntRowVec outside(2);
    outside << 1, 3;
    CHECK_THROWS_AS(csr_assem(outside, K, Matrix::Ones(2, 2)), std::invalid_argument);
    CHECK_THROWS_AS(csr_assem(edof.row(0), K, Matrix::Ones(3, 3)), std::invalid_argument);

    int dofs[2] = {1, 3};
    double Ke[4] = {1, 2, 3, 4};
    CHECK_FALSE(csr_add(K, 2, dofs, Ke));
}

TEST_CASE("csr_apply_bc: same solution and reactions as spsolveq", "[csr]")
{
    Problem p = cantilever(6, 2, 2);
    const BoxMesh &m = p.mesh;
    int ndofs = static_cast<int>(m.dofs.size());

    CsrMatrix K = csr_pattern(m.edof, ndofs);
    for (Eigen::Index e = 0; e < m.edof.rows(); e++)
        csr_assem(m.edof.row(e), K, elementStiffness(p, e));
    SpMatrix Korig = csr_to_sparse(K);

    // Clamped at x = 0, a prescribed (non-zero) settlement in z on the x = lx face, load in y
    auto [bc, bcVal] = apply_bc_3d(m.bdofs, IntColVec(), ColVec(), BoxFaceX0);
    std::tie(bc, bcVal) = apply_bc_3d(m.bdofs, bc, bcVal, BoxFaceX1, -1e-4, 3);

    ColVec f = ColVec::Zero(ndofs);
    apply_force_total_3d(m.bdofs, f, BoxFaceX1, 5e3, 2);
    f(10) += 1e3; // a load on a prescribed dof (x = 0), which goes to the reactions

    auto [aRef, QRef] = spsolveq(Korig, f, bc, bcVal);

    ColVec fsys = f;
    CsrPrescribed prescribed = csr_apply_bc(K, fsys, bc, bcVal);

    SpMatrix Ksys = csr_to_sparse(K);
    CHECK(maxAbs(SpMatrix(Ksys.transpose()) - Ksys) < 1e-14 * maxAbs(Ksys)); // still symmetric (to rounding)

    Eigen::SimplicialLLT<SpMatrix> solver(Ksys);
    REQUIRE(solver.info() == Eigen::Success);
    ColVec a = solver.solve(fsys);

    CHECK((a - aRef).cwiseAbs().maxCoeff() < 1e-9 * aRef.cwiseAbs().maxCoeff());
    for (Eigen::Index i = 0; i < bc.size(); i++)
        CHECK_THAT(a(bc(i) - 1), WithinAbs(bcVal(i), 1e-12 * 1e-4));

    ColVec Q = csr_reactions(prescribed, a);
    double scale = QRef.cwiseAbs().maxCoeff();
    for (Eigen::Index i = 0; i < bc.size(); i++)
        CHECK(std::abs(Q(bc(i) - 1) - QRef(bc(i) - 1)) < 1e-7 * scale);

    // Equilibrium in y: the reactions balance the applied loads (5e3 + 1e3)
    double sumY = 0.0;
    for (Eigen::Index n = 0; n < m.dofs.rows(); n++)
        sumY += Q(m.dofs(n, 1) - 1);
    CHECK_THAT(sumY, WithinRel(-6e3, 1e-8));
}

TEST_CASE("csr_apply_bc: invalid input leaves K and f unchanged", "[csr]")
{
    IntMatrix edof(1, 2);
    edof << 1, 2;
    CsrMatrix K = csr_pattern(edof, 3); // dof 3 is not connected
    csr_assem(edof.row(0), K, (Matrix(2, 2) << 2, -1, -1, 2).finished());
    ColVec f = ColVec::Ones(3);
    auto values = K.values;

    IntColVec dup(2), outside(1), unconnected(1);
    dup << 1, 1;
    outside << 4;
    unconnected << 3;
    CHECK_THROWS_AS(csr_apply_bc(K, f, dup), std::invalid_argument);
    CHECK_THROWS_AS(csr_apply_bc(K, f, outside), std::invalid_argument);
    CHECK_THROWS_AS(csr_apply_bc(K, f, unconnected), std::invalid_argument);
    CHECK_THROWS_AS(csr_apply_bc(K, f, unconnected, ColVec::Zero(2)), std::invalid_argument);
    CHECK(K.values == values);
    CHECK(f == ColVec::Ones(3));
}
