//
// Post-processing: element stresses of a brick mesh, von Mises kernel, nodal values
//

#include <calfem/calfem.h>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <stdexcept>

using namespace calfem;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

TEST_CASE("kernels::von_mises: same as effmises", "[postprocess]")
{
    Matrix es(3, 6);
    es << 100, -20, 35, 12, -7, 4, //
        1, 1, 1, 0, 0, 0,          // hydrostatic
        0, 0, 0, 10, 0, 0;         // pure shear
    ColVec ref = effmises(es, 4);
    for (int i = 0; i < 3; i++)
    {
        double s[6];
        for (int r = 0; r < 6; r++)
            s[r] = es(i, r);
        CHECK_THAT(kernels::von_mises(s), WithinRel(ref(i), 1e-15));
    }
    CHECK_THAT(ref(1), WithinAbs(0.0, 1e-15));
    CHECK_THAT(ref(2), WithinRel(10.0 * std::sqrt(3.0), 1e-15));
}

TEST_CASE("soli8_stresses: mean of soli8s over the Gauss points", "[postprocess]")
{
    // A distorted mesh: move the inner nodes of a box
    BoxMesh m = box_mesh(3, 2, 2, 1.5, 0.6, 0.4);
    for (Eigen::Index n = 0; n < m.coords.rows(); n++)
    {
        double x = m.coords(n, 0), y = m.coords(n, 1);
        m.coords(n, 2) += 0.02 * std::sin(5.0 * x) * std::cos(3.0 * y);
    }
    Matrix D = hooke(4, 70e9, 0.33);
    int ndofs = static_cast<int>(m.dofs.size());

    ColVec a(ndofs);
    for (int i = 0; i < ndofs; i++)
        a(i) = 1e-4 * std::sin(0.3 * i + 0.2);

    Matrix ed = extract_eldisp(m.edof, a);

    for (int ir = 1; ir <= 3; ir++)
    {
        CAPTURE(ir);
        auto [es, seff] = soli8_stresses(m, D, ir, a);
        REQUIRE(es.rows() == m.edof.rows());
        REQUIRE(es.cols() == 6);
        REQUIRE(seff.size() == m.edof.rows());

        RowVec ep(1);
        ep << ir;
        for (Eigen::Index e = 0; e < m.edof.rows(); e++)
        {
            RowVec ex(8), ey(8), ez(8);
            for (int k = 0; k < 8; k++)
            {
                auto n = m.topo(e, k) - 1;
                ex(k) = m.coords(n, 0);
                ey(k) = m.coords(n, 1);
                ez(k) = m.coords(n, 2);
            }
            auto [et, esg, eci] = soli8s(ex, ey, ez, ep, D, RowVec(ed.row(e)));
            RowVec mean = esg.colwise().mean();
            double scale = mean.cwiseAbs().maxCoeff();
            CHECK((es.row(e) - mean).cwiseAbs().maxCoeff() < 1e-12 * scale);
            CHECK_THAT(seff(e), WithinRel(effmises(Matrix(mean), 4)(0), 1e-12));
        }
    }
}

TEST_CASE("soli8_stresses: uniform tension is exact", "[postprocess]")
{
    // Symmetry planes x = 0, y = 0, z = 0 and an extension delta at x = lx: a uniform uniaxial
    // stress E delta / lx, which the trilinear bricks represent exactly.
    const double E = 210e9, nu = 0.3, lx = 2.0, delta = 1e-3;
    BoxMesh m = box_mesh(6, 2, 3, lx, 0.3, 0.2);
    Matrix D = hooke(4, E, nu);

    auto [bc, bcVal] = apply_bc_3d(m.bdofs, IntColVec(), ColVec(), BoxFaceX0, 0.0, 1);
    std::tie(bc, bcVal) = apply_bc_3d(m.bdofs, bc, bcVal, BoxFaceY0, 0.0, 2);
    std::tie(bc, bcVal) = apply_bc_3d(m.bdofs, bc, bcVal, BoxFaceZ0, 0.0, 3);
    std::tie(bc, bcVal) = apply_bc_3d(m.bdofs, bc, bcVal, BoxFaceX1, delta, 1);

    Soli8Operator K(m, D);
    ColVec f = ColVec::Zero(K.size());
    K.apply_bc(f, bc, bcVal);
    CgOptions options;
    options.tol = 1e-12;
    auto [a, info] = pcg(K, f, options);

    auto [es, seff] = soli8_stresses(m, D, 2, a);
    double sigma = E * delta / lx;
    for (Eigen::Index e = 0; e < es.rows(); e++)
    {
        CHECK_THAT(es(e, 0), WithinRel(sigma, 1e-8));
        for (int r = 1; r < 6; r++)
            CHECK_THAT(es(e, r), WithinAbs(0.0, 1e-8 * sigma));
        CHECK_THAT(seff(e), WithinRel(sigma, 1e-8));
    }

    // Lateral contraction at the free corner
    Matrix u = nodal_values(m.dofs, a);
    Eigen::Index corner = u.rows() - 1; // (lx, ly, lz), numbered last
    CHECK_THAT(u(corner, 0), WithinRel(delta, 1e-8));
    CHECK_THAT(u(corner, 1), WithinRel(-nu * delta / lx * 0.3, 1e-8));
    CHECK_THAT(u(corner, 2), WithinRel(-nu * delta / lx * 0.2, 1e-8));
}

TEST_CASE("nodal_values and soli8_stresses: invalid input", "[postprocess]")
{
    BoxMesh m = box_mesh(2, 1, 1, 1.0, 1.0, 1.0);
    Matrix D = hooke(4, 1.0, 0.3);
    ColVec a = ColVec::Zero(m.dofs.size());

    Matrix u = nodal_values(m.dofs, a);
    CHECK(u.rows() == m.dofs.rows());
    CHECK(u.cols() == 3);
    CHECK_THROWS_AS(nodal_values(m.dofs, ColVec::Zero(3)), std::invalid_argument);

    CHECK_THROWS_AS(soli8_stresses(m, D, 2, ColVec::Zero(5)), std::invalid_argument);
    CHECK_THROWS_AS(soli8_stresses(m, D, 2, ColVec()), std::invalid_argument);
    CHECK_THROWS_AS(soli8_stresses(m, D, 0, a), std::invalid_argument);

    BoxMesh inverted = m;
    inverted.topo.row(0) = m.topo.row(0)(std::vector<Eigen::Index>{4, 5, 6, 7, 0, 1, 2, 3});
    CHECK_THROWS_AS(soli8_stresses(inverted, D, 2, a), std::invalid_argument);
}
