//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

// Post-processing of complete meshes: element stresses of a brick mesh in one call, and nodal
// fields from the global solution vector (e.g. for calfem/vtk.h).

#pragma once

#include <calfem/structured_mesh.h>
#include <calfem/types.h>

#include <tuple>

namespace calfem {

// ---- Element stresses of a mesh of 8-node bricks ----
//
//   auto [es, seff] = soli8_stresses(coords, topo, edof, D, ir, a);
//   auto [es, seff] = soli8_stresses(mesh, D, ir, a);       // BoxMesh with 3 dofs per node
//
// For every element, the stresses at the ir x ir x ir Gauss points (soli8s) averaged over the
// points, es (nel x 6, [xx, yy, zz, xy, xz, yz]), and the von Mises stress of that average, seff
// (nel). The input is as for Soli8Operator (calfem/iterative.h); a is the global displacement
// vector, and the dofs in edof must lie in 1..a.size(). The average is the arithmetic mean of the
// Gauss point values, the volume average for an undistorted (parallelepiped) element.
//
// Throws std::invalid_argument for inconsistent input, a dof outside a, or an element with a
// non-positive Jacobian determinant.
std::tuple<Matrix, ColVec> soli8_stresses(const Matrix &coords, const IntMatrix &topo, const IntMatrix &edof,
                                          const Matrix &D, int ir, const ColVec &a);
std::tuple<Matrix, ColVec> soli8_stresses(const BoxMesh &mesh, const Matrix &D, int ir, const ColVec &a);

// ---- Nodal values ----
//
//   Matrix u = nodal_values(dofs, a);
//
// The values of a at the dofs of each node: u(n, j) = a(dofs(n, j) - 1), nnodes x dofs per node
// (displacements per node for writing or plotting). Throws std::invalid_argument for a dof outside
// 1..a.size().
Matrix nodal_values(const IntMatrix &dofs, const ColVec &a);

} // namespace calfem
