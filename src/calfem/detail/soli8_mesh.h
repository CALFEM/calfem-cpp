//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

// Mesh of 8-node bricks as flat, zero-based arrays for the element loops of Soli8Operator and
// soli8_stresses (not installed).

#pragma once

#include <calfem/types.h>

#include <cstdint>
#include <string>
#include <vector>

namespace calfem::detail {

struct Soli8Mesh {
    std::int64_t ndofs = 0;
    std::int64_t nel = 0;
    int ir = 2;
    std::vector<double> coords; // nnodes * 3
    std::vector<int> topo;      // nel * 8, zero-based
    std::vector<int> edof;      // nel * 24, zero-based
    double D[36] = {};          // row-major

    // Node coordinates of element e, node by node
    void element_coords(std::int64_t e, double xe[24]) const
    {
        const int *nodes = &topo[8 * e];
        for (int a = 0; a < 8; a++)
            for (int c = 0; c < 3; c++)
                xe[3 * a + c] = coords[3 * nodes[a] + c];
    }
};

// Checks and copies the input (see Soli8Operator in calfem/iterative.h). With ndofs = 0 the largest
// dof in edof is used. Throws std::invalid_argument, with caller in the message, for inconsistent
// sizes, nodes or dofs out of range or an unsupported ir. Element geometry is not checked here.
Soli8Mesh make_soli8_mesh(const std::string &caller, const Matrix &coords, const IntMatrix &topo,
                          const IntMatrix &edof, const Matrix &D, int ir, int ndofs);

} // namespace calfem::detail
