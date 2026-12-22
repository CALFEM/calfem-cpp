//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

// VTK XML unstructured grid output (.vtu, and .pvtu for meshes split into pieces) for ParaView
// and VisIt.
//
//   VtkGrid grid{mesh.coords, mesh.topo};
//   grid.point_data.push_back({"displacement", nodal_values(mesh.dofs, a)});
//   grid.cell_data.push_back({"stress", es, {"xx", "yy", "zz", "xy", "xz", "yz"}});
//   grid.cell_data.push_back({"von Mises", seff});
//   write_vtu("cantilever.vtu", grid);
//
// A parallel program writes one .vtu per process (its own cells, with the points they use) and
// one process writes the .pvtu that lists them:
//
//   write_vtu("cantilever_" + std::to_string(rank) + ".vtu", localGrid);
//   if (rank == 0)
//       write_pvtu("cantilever.pvtu", {"cantilever_0.vtu", "cantilever_1.vtu", ...}, localGrid);
//
// Points, connectivity and offsets are written as Float64 and Int64 (so meshes with more than
// 2^31 entries work), cell types as UInt8, data as Float64.

#pragma once

#include <calfem/types.h>

#include <string>
#include <vector>

namespace calfem {

// How the arrays are stored in the file:
//   Ascii     text, readable but large and slow (small meshes, debugging)
//   Binary    inline base64, portable XML (a third larger than the data)
//   Appended  raw bytes after the XML, the smallest and fastest (default)
enum class VtkFormat { Ascii, Binary, Appended };

// VTK cell types. The CALFEM node orders are the VTK ones: counter-clockwise corners, then the
// mid-side nodes in edge order (quad8, tri6), and for bricks four bottom corners then the four
// above them.
enum class VtkCell : int {
    Auto = 0, // from the nodes per cell (see VtkGrid)
    Line = 3,
    Triangle = 5,
    Quad = 9,
    Tetra = 10,
    Hexahedron = 12,
    QuadraticTriangle = 22,
    QuadraticQuad = 23
};

// A data array: one row per point (or cell), one column per component. components optionally
// names the components (as shown in ParaView).
struct VtkField {
    std::string name;
    Matrix values;
    std::vector<std::string> components;
};

// The grid: points (nnodes x 1, 2 or 3 coordinates, missing ones zero) and cells (nel x nodes per
// cell, 1-based node numbers as in topo), all of one cell type. VtkCell::Auto uses the number of
// nodes per cell: 2 line, 3 triangle, 4 quad for 2D points and tetrahedron for 3D points, 6
// quadratic triangle, 8 hexahedron for 3D points and quadratic quad for 2D points.
struct VtkGrid {
    Matrix points;
    IntMatrix cells;
    VtkCell cell_type = VtkCell::Auto;
    std::vector<VtkField> point_data;
    std::vector<VtkField> cell_data;
};

// Writes grid to filename (.vtu). Throws std::invalid_argument for inconsistent input (a node
// number outside 1..points.rows(), a field with the wrong number of rows, a cell type that does
// not match the nodes per cell) and std::runtime_error if the file cannot be written.
void write_vtu(const std::string &filename, const VtkGrid &grid, VtkFormat format = VtkFormat::Appended);

// Writes the parallel file filename (.pvtu) listing the pieces (.vtu file names, relative to the
// .pvtu file). Only the names and components of the fields in grid are used: every piece must
// have the same fields. Throws std::invalid_argument for no pieces and std::runtime_error if the
// file cannot be written.
void write_pvtu(const std::string &filename, const std::vector<std::string> &pieces, const VtkGrid &grid);

} // namespace calfem
