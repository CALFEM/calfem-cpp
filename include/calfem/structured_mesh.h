//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

// Structured meshes of simple shapes, generated directly (no geometry description or external
// mesher). Intended for scalable test and benchmark problems: the mesh size is a parameter and
// generation is cheap even for millions of elements.

#pragma once

#include <calfem/boundary.h>
#include <calfem/types.h>

#include <map>
#include <vector>

namespace calfem {

// Face markers of box_mesh, used as keys in BoxMesh::bdofs and BoxMesh::bnodes
enum BoxFace : int {
    BoxFaceX0 = 1, // x = 0
    BoxFaceX1 = 2, // x = lx
    BoxFaceY0 = 3, // y = 0
    BoxFaceY1 = 4, // y = ly
    BoxFaceZ0 = 5, // z = 0
    BoxFaceZ1 = 6  // z = lz
};

struct BoxMesh {
    Matrix coords;                           // nnodes x 3 node coordinates
    IntMatrix edof;                          // nel x (8 * dofs_per_node) element dofs (1-based)
    IntMatrix dofs;                          // nnodes x dofs_per_node node dofs (1-based)
    BoundaryDofs bdofs;                      // face marker (BoxFace) -> dofs on the face, node by node
    IntMatrix topo;                          // nel x 8 element nodes (1-based), CALFEM brick order
    std::map<int, std::vector<int>> bnodes;  // face marker (BoxFace) -> nodes on the face (1-based)
    int nx = 0, ny = 0, nz = 0;              // elements in each direction
};

// ---- Box of 8-node bricks ----
//
//   BoxMesh mesh = box_mesh(40, 4, 4, 4.0, 0.4, 0.4);    // 3 dofs per node
//   auto [coords, edof, dofs, bdofs, topo, bnodes, nx, ny, nz] = box_mesh(40, 4, 4, 4.0, 0.4, 0.4);
//
// Meshes the box [0, lx] x [0, ly] x [0, lz] with nx x ny x nz equal bricks for soli8e /
// soli8s (and flw3i8e with dofs_per_node = 1). The first members follow create_mesh (coords,
// edof, dofs, bdofs), so the boundary helpers (apply_bc_3d, apply_force_total_3d, ...) work with
// the face markers of BoxFace.
//
// Numbering: node (i, j, k) at (i lx/nx, j ly/ny, k lz/nz) gets number
// 1 + k + (nz + 1) (j + (ny + 1) i), element (i, j, k) the row k + nz (j + ny i). z runs
// fastest and x slowest, so that
//  - for a long body along x (cantilever) the matrix bandwidth is small, about 3 (ny + 1) (nz + 1)
//    dofs with three dofs per node, and
//  - a slab partition along x (MPI) gives contiguous ranges of nodes, dofs and elements.
// Node dofs are numbered node by node: dofs(n, d) = dofs_per_node * n + d + 1 (zero-based n, d).
// Element nodes follow CALFEM's brick order (counter-clockwise at z = z_k seen from +z, then the
// same at z = z_{k+1}), which gives a positive Jacobian.
//
// Throws std::invalid_argument if nx, ny, nz or dofs_per_node is less than 1 or a side length is
// not positive, or if the number of dofs does not fit in an int.
BoxMesh box_mesh(int nx, int ny, int nz, double lx, double ly, double lz, int dofs_per_node = 3);

} // namespace calfem
