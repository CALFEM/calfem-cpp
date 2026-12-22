//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

#include "soli8_mesh.h"

#include <calfem/kernels/soli8.h>

#include <stdexcept>

namespace calfem::detail {

Soli8Mesh make_soli8_mesh(const std::string &caller, const Matrix &coords, const IntMatrix &topo,
                          const IntMatrix &edof, const Matrix &D, int ir, int ndofs)
{
    auto nnodes = static_cast<std::int64_t>(coords.rows());

    if (coords.cols() != 3)
        throw std::invalid_argument(caller + ": coords must have 3 columns.");
    if (topo.cols() != 8)
        throw std::invalid_argument(caller + ": topo must have 8 columns.");
    if (edof.cols() != 24 || edof.rows() != topo.rows())
        throw std::invalid_argument(caller + ": edof must be " + std::to_string(topo.rows()) +
                                    " x 24 (one row per element in topo).");
    if (D.rows() != 6 || D.cols() != 6)
        throw std::invalid_argument(caller + ": D must be 6 x 6.");
    if (kernels::soli8_ngp(ir) == 0)
        throw std::invalid_argument(caller + ": ir must be 1, 2 or 3.");
    if (ndofs < 0)
        throw std::invalid_argument(caller + ": ndofs must not be negative.");

    if (ndofs == 0 && edof.size() > 0)
        ndofs = edof.maxCoeff();

    Soli8Mesh m;
    m.ndofs = ndofs;
    m.nel = topo.rows();
    m.ir = ir;

    m.coords.resize(static_cast<std::size_t>(nnodes) * 3);
    for (std::int64_t n = 0; n < nnodes; n++)
        for (int c = 0; c < 3; c++)
            m.coords[3 * n + c] = coords(n, c);

    m.topo.resize(static_cast<std::size_t>(m.nel) * 8);
    m.edof.resize(static_cast<std::size_t>(m.nel) * 24);
    for (std::int64_t e = 0; e < m.nel; e++)
    {
        for (int a = 0; a < 8; a++)
        {
            int node = topo(e, a);
            if (node < 1 || node > nnodes)
                throw std::invalid_argument(caller + ": node " + std::to_string(node) + " in element row " +
                                            std::to_string(e + 1) + " is outside 1.." + std::to_string(nnodes) + ".");
            m.topo[8 * e + a] = node - 1;
        }
        for (int i = 0; i < 24; i++)
        {
            int dof = edof(e, i);
            if (dof < 1 || dof > ndofs)
                throw std::invalid_argument(caller + ": dof " + std::to_string(dof) + " in element row " +
                                            std::to_string(e + 1) + " is outside 1.." + std::to_string(ndofs) + ".");
            m.edof[24 * e + i] = dof - 1;
        }
    }

    for (int r = 0; r < 6; r++)
        for (int c = 0; c < 6; c++)
            m.D[6 * r + c] = D(r, c);

    return m;
}

} // namespace calfem::detail
