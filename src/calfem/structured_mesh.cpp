//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

#include <calfem/structured_mesh.h>

#include <climits>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace calfem {

BoxMesh box_mesh(int nx, int ny, int nz, double lx, double ly, double lz, int dofs_per_node)
{
    if (nx < 1 || ny < 1 || nz < 1)
        throw std::invalid_argument("box_mesh: nx, ny and nz must be at least 1.");
    if (!(lx > 0.0) || !(ly > 0.0) || !(lz > 0.0))
        throw std::invalid_argument("box_mesh: the side lengths must be positive.");
    if (dofs_per_node < 1)
        throw std::invalid_argument("box_mesh: dofs_per_node must be at least 1.");

    std::int64_t nnodes64 = std::int64_t(nx + 1) * (ny + 1) * (nz + 1);
    std::int64_t nel64 = std::int64_t(nx) * ny * nz;
    if (nnodes64 * dofs_per_node > INT_MAX)
        throw std::invalid_argument("box_mesh: the number of dofs (" + std::to_string(nnodes64 * dofs_per_node) +
                                    ") does not fit in an int.");

    auto nnodes = static_cast<Eigen::Index>(nnodes64);
    auto nel = static_cast<Eigen::Index>(nel64);
    int dpn = dofs_per_node;

    // Zero-based node and element numbers, z fastest, x slowest
    auto node = [ny, nz](int i, int j, int k) { return k + (nz + 1) * (j + (ny + 1) * i); };

    BoxMesh m;
    m.nx = nx;
    m.ny = ny;
    m.nz = nz;

    m.coords.resize(nnodes, 3);
    m.dofs.resize(nnodes, dpn);
    for (int i = 0; i <= nx; i++)
        for (int j = 0; j <= ny; j++)
            for (int k = 0; k <= nz; k++)
            {
                int n = node(i, j, k);
                m.coords(n, 0) = lx * i / nx;
                m.coords(n, 1) = ly * j / ny;
                m.coords(n, 2) = lz * k / nz;
                for (int d = 0; d < dpn; d++)
                    m.dofs(n, d) = dpn * n + d + 1;
            }

    m.topo.resize(nel, 8);
    m.edof.resize(nel, 8 * dpn);
    for (int i = 0; i < nx; i++)
        for (int j = 0; j < ny; j++)
            for (int k = 0; k < nz; k++)
            {
                int e = k + nz * (j + ny * i);
                int en[8] = {node(i, j, k),         node(i + 1, j, k),         node(i + 1, j + 1, k),
                             node(i, j + 1, k),     node(i, j, k + 1),         node(i + 1, j, k + 1),
                             node(i + 1, j + 1, k + 1), node(i, j + 1, k + 1)};
                for (int a = 0; a < 8; a++)
                {
                    m.topo(e, a) = en[a] + 1;
                    for (int d = 0; d < dpn; d++)
                        m.edof(e, dpn * a + d) = dpn * en[a] + d + 1;
                }
            }

    // Faces: nodes in ascending order, their dofs node by node
    auto addFace = [&](int marker, auto onFace) {
        auto &nodes = m.bnodes[marker];
        auto &dofs = m.bdofs[marker];
        for (int i = 0; i <= nx; i++)
            for (int j = 0; j <= ny; j++)
                for (int k = 0; k <= nz; k++)
                    if (onFace(i, j, k))
                    {
                        int n = node(i, j, k);
                        nodes.push_back(n + 1);
                        for (int d = 0; d < dpn; d++)
                            dofs.push_back(dpn * n + d + 1);
                    }
    };

    addFace(BoxFaceX0, [](int i, int, int) { return i == 0; });
    addFace(BoxFaceX1, [nx](int i, int, int) { return i == nx; });
    addFace(BoxFaceY0, [](int, int j, int) { return j == 0; });
    addFace(BoxFaceY1, [ny](int, int j, int) { return j == ny; });
    addFace(BoxFaceZ0, [](int, int, int k) { return k == 0; });
    addFace(BoxFaceZ1, [nz](int, int, int k) { return k == nz; });

    return m;
}

} // namespace calfem
