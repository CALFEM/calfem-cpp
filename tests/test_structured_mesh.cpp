//
// Structured meshes (box_mesh)
//

#include <calfem/calfem.h>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <set>
#include <stdexcept>

using namespace calfem;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

TEST_CASE("box_mesh: sizes, numbering and coordinates", "[structured_mesh]")
{
    int nx = 4, ny = 3, nz = 2;
    double lx = 2.0, ly = 1.5, lz = 0.5;
    BoxMesh m = box_mesh(nx, ny, nz, lx, ly, lz);

    int nnodes = (nx + 1) * (ny + 1) * (nz + 1);
    REQUIRE(m.coords.rows() == nnodes);
    REQUIRE(m.coords.cols() == 3);
    REQUIRE(m.dofs.rows() == nnodes);
    REQUIRE(m.dofs.cols() == 3);
    REQUIRE(m.topo.rows() == nx * ny * nz);
    REQUIRE(m.topo.cols() == 8);
    REQUIRE(m.edof.rows() == nx * ny * nz);
    REQUIRE(m.edof.cols() == 24);
    CHECK(m.nx == nx);
    CHECK(m.ny == ny);
    CHECK(m.nz == nz);

    // z fastest, x slowest
    CHECK(m.coords.row(0) == RowVec3(0, 0, 0));
    CHECK_THAT(m.coords(1, 2), WithinAbs(lz / nz, 1e-15));
    CHECK_THAT(m.coords(nz + 1, 1), WithinAbs(ly / ny, 1e-15));
    CHECK_THAT(m.coords((ny + 1) * (nz + 1), 0), WithinAbs(lx / nx, 1e-15));
    CHECK(m.coords.row(nnodes - 1) == RowVec3(lx, ly, lz));

    // dofs node by node, edof consistent with topo and dofs
    CHECK(m.dofs(5, 0) == 16);
    CHECK(m.dofs(5, 2) == 18);
    for (Eigen::Index e = 0; e < m.topo.rows(); e++)
        for (int a = 0; a < 8; a++)
            for (int d = 0; d < 3; d++)
                CHECK(m.edof(e, 3 * a + d) == m.dofs(m.topo(e, a) - 1, d));

    // Element (i, j, k) = (1, 2, 1): row k + nz (j + ny i), node (i, j, k) as its first node
    Eigen::Index e = 1 + nz * (2 + ny * 1);
    CHECK(m.coords.row(m.topo(e, 0) - 1).isApprox(RowVec3(lx / nx, 2 * ly / ny, lz / nz)));
    CHECK(m.coords.row(m.topo(e, 6) - 1).isApprox(RowVec3(2 * lx / nx, 3 * ly / ny, 2 * lz / nz)));
}

TEST_CASE("box_mesh: faces", "[structured_mesh]")
{
    int nx = 3, ny = 2, nz = 4;
    BoxMesh m = box_mesh(nx, ny, nz, 3.0, 2.0, 4.0);

    struct Face {
        int marker, axis;
        double value;
        int count;
    };
    Face faces[] = {{BoxFaceX0, 0, 0.0, (ny + 1) * (nz + 1)}, {BoxFaceX1, 0, 3.0, (ny + 1) * (nz + 1)},
                    {BoxFaceY0, 1, 0.0, (nx + 1) * (nz + 1)}, {BoxFaceY1, 1, 2.0, (nx + 1) * (nz + 1)},
                    {BoxFaceZ0, 2, 0.0, (nx + 1) * (ny + 1)}, {BoxFaceZ1, 2, 4.0, (nx + 1) * (ny + 1)}};

    for (const auto &face : faces)
    {
        const auto &nodes = m.bnodes.at(face.marker);
        const auto &dofs = m.bdofs.at(face.marker);
        REQUIRE(static_cast<int>(nodes.size()) == face.count);
        REQUIRE(dofs.size() == 3 * nodes.size());

        for (std::size_t i = 0; i < nodes.size(); i++)
        {
            CHECK(m.coords(nodes[i] - 1, face.axis) == face.value);
            for (int d = 0; d < 3; d++)
                CHECK(dofs[3 * i + d] == m.dofs(nodes[i] - 1, d));
        }
    }

    // Usable with the boundary helpers: clamp x = 0, total load on x = lx in z
    auto [bc, bcVal] = apply_bc_3d(m.bdofs, IntColVec(), ColVec(), BoxFaceX0);
    CHECK(bc.size() == 3 * (ny + 1) * (nz + 1));

    ColVec f = ColVec::Zero(m.dofs.size());
    apply_force_total_3d(m.bdofs, f, BoxFaceX1, -100.0, 3);
    CHECK_THAT(f.sum(), WithinRel(-100.0, 1e-14));
}

TEST_CASE("box_mesh: elements are valid bricks filling the box", "[structured_mesh]")
{
    BoxMesh m = box_mesh(3, 2, 2, 1.5, 1.0, 0.8);
    double Dr[36];
    Matrix D = hooke(4, 1.0, 0.25);
    for (int r = 0; r < 6; r++)
        for (int c = 0; c < 6; c++)
            Dr[6 * r + c] = D(r, c);

    double volume = 0.0;
    for (Eigen::Index e = 0; e < m.topo.rows(); e++)
    {
        double xe[24];
        for (int a = 0; a < 8; a++)
            for (int c = 0; c < 3; c++)
                xe[3 * a + c] = m.coords(m.topo(e, a) - 1, c);

        double Ke[576], fe[24], eq[3] = {0.0, 0.0, 1.0};
        CHECK(kernels::soli8e(xe, Dr, 2, Ke, eq, fe) > 0.0);
        for (int k = 0; k < 8; k++)
            volume += fe[3 * k + 2];
    }
    CHECK_THAT(volume, WithinRel(1.5 * 1.0 * 0.8, 1e-12));

    // Every node is used
    std::set<int> used(m.topo.data(), m.topo.data() + m.topo.size());
    CHECK(static_cast<Eigen::Index>(used.size()) == m.coords.rows());
}

TEST_CASE("box_mesh: dofs per node and invalid input", "[structured_mesh]")
{
    BoxMesh m = box_mesh(2, 2, 2, 1.0, 1.0, 1.0, 1);
    CHECK(m.edof.cols() == 8);
    CHECK(m.edof == m.topo);
    CHECK(m.bdofs.at(BoxFaceZ1) == m.bnodes.at(BoxFaceZ1));

    CHECK_THROWS_AS(box_mesh(0, 1, 1, 1.0, 1.0, 1.0), std::invalid_argument);
    CHECK_THROWS_AS(box_mesh(1, 1, 1, 1.0, -1.0, 1.0), std::invalid_argument);
    CHECK_THROWS_AS(box_mesh(1, 1, 1, 1.0, 1.0, 1.0, 0), std::invalid_argument);
    CHECK_THROWS_AS(box_mesh(2000, 2000, 2000, 1.0, 1.0, 1.0), std::invalid_argument); // dofs overflow int
}
