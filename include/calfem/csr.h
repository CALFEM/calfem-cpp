//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

// Compressed sparse row (CSR) matrices with a precomputed sparsity pattern.
//
// An alternative to spassem with triplet lists for large problems. spassem stores one triplet per
// element matrix entry (576 for an 8-node brick with 3 dofs per node) before
// SpMatrix::setFromTriplets sums them, which needs far more memory than the matrix itself and
// is hard to parallelise. Here the pattern is built once from edof, and the element matrices are
// added directly into the stored values:
//
//   CsrMatrix K = csr_pattern(edof, ndofs);        // structure, values zero
//   for (e = 0; e < nel; e++)
//       csr_assem(edof.row(e), K, Ke);             // K.values += Ke
//   auto bc = csr_apply_bc(K, f, bcDofs, bcVals);  // in place, keeps K symmetric
//   ... solve K a = f ...
//   ColVec Q = csr_reactions(bc, a);
//
// The arrays are plain std::vectors, so that they can be handed to OpenMP loops, MPI or GPU
// memory as they are. Row pointers are 64-bit (the number of non-zeros of a 3D problem passes
// 2^31 at around 10 million dofs), column indices are zero-based int.

#pragma once

#include <calfem/types.h>

#include <cstdint>
#include <vector>

namespace calfem {

struct CsrMatrix {
    std::int64_t rows = 0;
    std::int64_t cols = 0;
    std::vector<std::int64_t> row_ptr; // rows + 1 entries, row r is [row_ptr[r], row_ptr[r + 1])
    std::vector<int> col_idx;          // zero-based column of each stored entry, ascending in each row
    std::vector<double> values;        // value of each stored entry

    std::int64_t nnz() const
    {
        return static_cast<std::int64_t>(col_idx.size());
    }

    // Zero-based position of entry (r, c) in col_idx/values, or -1 if it is not stored
    std::int64_t find(std::int64_t r, int c) const;
};

// ---- Pattern ----
//
//   K = csr_pattern(edof, ndofs)
//
// Square ndofs x ndofs matrix with an entry (r, c) for every pair of dofs r, c that share an
// element (rows of edof, 1-based dofs), values zero. With ndofs = 0 the largest dof in edof is
// used. The pattern is structurally symmetric, and every dof that appears in edof has its
// diagonal entry. Throws std::invalid_argument for a dof less than 1 or greater than ndofs.
CsrMatrix csr_pattern(const IntMatrix &edof, int ndofs = 0);

// ---- Assembly ----
//
//   csr_assem(edof_row, K, Ke)            csr_assem(edof.row(e), K, Ke);
//   csr_assem(edof_row, K, Ke, f, fe)     csr_assem(edof.row(e), K, Ke, f, fe);
//
// Adds the element matrix Ke (and fe to f) at the dofs edof_row (1-based), as assem and spassem
// do. K must contain every entry (built with csr_pattern from an edof containing edof_row);
// throws std::invalid_argument otherwise.
void csr_assem(const IntRowVec &edofRow, CsrMatrix &K, const Matrix &Ke);
void csr_assem(const IntRowVec &edofRow, CsrMatrix &K, const Matrix &Ke, ColVec &f, const ColVec &fe);

// Low-level form for element loops (no Eigen types, no exceptions): adds the row-major n x n
// matrix Ke at the 1-based dofs[0..n-1]. Returns false, after adding the entries that exist, if
// an entry is missing from the pattern. Entries are located by binary search in each row.
bool csr_add(CsrMatrix &K, int n, const int *dofs, const double *Ke);

// ---- Boundary conditions ----
//
//   bc = csr_apply_bc(K, f, bcDofs, bcVals)
//
// Applies prescribed values in place, without changing the pattern: the known values are moved
// to the right-hand side (f -= K(:, p) bcVals), the rows and columns of the prescribed dofs are
// zeroed except for the diagonal, and f(p) = K(p, p) bcVals. The diagonal is kept (rather than
// set to one) so the matrix stays symmetric with eigenvalues of the original scale, which
// matters for iterative solvers. A zero diagonal is replaced by 1. The solution of the modified
// system is the solution of the constrained problem, including the prescribed values.
//
// The returned CsrPrescribed keeps what is needed for the reaction forces. Throws
// std::invalid_argument for an invalid or repeated dof, a prescribed dof without a stored
// diagonal entry, or if bcVals and bcDofs differ in size. K and f are unchanged in that case.
struct CsrPrescribed {
    IntColVec dofs;   // prescribed dofs (1-based), as given
    ColVec values;    // prescribed values
    CsrMatrix rows;   // the original rows of K at dofs (dofs.size() x K.cols)
    ColVec f;         // the original f at dofs
};

CsrPrescribed csr_apply_bc(CsrMatrix &K, ColVec &f, const IntColVec &bcDofs, const ColVec &bcVals);
CsrPrescribed csr_apply_bc(CsrMatrix &K, ColVec &f, const IntColVec &bcDofs); // prescribed values zero

//   Q = csr_reactions(bc, a)
//
// Reaction forces Q = K a - f at the prescribed dofs, with the original K and f. Q has the size
// of a and is zero at the free dofs (where K a - f vanishes for an exact solution).
ColVec csr_reactions(const CsrPrescribed &bc, const ColVec &a);

// ---- Conversion ----

// The matrix as an Eigen sparse matrix (e.g. to check results with spsolveq or Eigen's solvers)
SpMatrix csr_to_sparse(const CsrMatrix &K);

} // namespace calfem
