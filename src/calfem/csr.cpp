//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

#include <calfem/csr.h>

#include <algorithm>
#include <stdexcept>
#include <string>

namespace calfem {

std::int64_t CsrMatrix::find(std::int64_t r, int c) const
{
    if (r < 0 || r >= rows)
        return -1;

    auto begin = col_idx.begin() + row_ptr[r];
    auto end = col_idx.begin() + row_ptr[r + 1];
    auto it = std::lower_bound(begin, end, c);
    return (it != end && *it == c) ? static_cast<std::int64_t>(it - col_idx.begin()) : -1;
}

CsrMatrix csr_pattern(const IntMatrix &edof, int ndofs)
{
    auto nel = static_cast<std::int64_t>(edof.rows());
    int m = static_cast<int>(edof.cols());

    if (ndofs == 0 && edof.size() > 0)
        ndofs = edof.maxCoeff();
    if (ndofs < 0)
        throw std::invalid_argument("csr_pattern: ndofs must not be negative.");

    // Element dofs, zero-based, element by element
    std::vector<int> ed(static_cast<std::size_t>(nel) * m);
    for (std::int64_t e = 0; e < nel; e++)
        for (int j = 0; j < m; j++)
        {
            int dof = edof(e, j);
            if (dof < 1 || dof > ndofs)
                throw std::invalid_argument("csr_pattern: dof " + std::to_string(dof) + " in element row " +
                                            std::to_string(e) + " is outside 1.." + std::to_string(ndofs) + ".");
            ed[e * m + j] = dof - 1;
        }

    // Elements of each dof (CSR layout)
    std::vector<std::int64_t> dofElPtr(static_cast<std::size_t>(ndofs) + 1, 0);
    for (int d : ed)
        dofElPtr[d + 1]++;
    for (int d = 0; d < ndofs; d++)
        dofElPtr[d + 1] += dofElPtr[d];

    std::vector<std::int64_t> dofEl(ed.size());
    {
        std::vector<std::int64_t> next(dofElPtr.begin(), dofElPtr.end() - 1);
        for (std::int64_t e = 0; e < nel; e++)
            for (int j = 0; j < m; j++)
                dofEl[next[ed[e * m + j]]++] = e;
    }

    CsrMatrix K;
    K.rows = ndofs;
    K.cols = ndofs;
    K.row_ptr.assign(static_cast<std::size_t>(ndofs) + 1, 0);

    // Two passes over the rows: count the distinct columns, then store them. marker[c] == r marks
    // column c as already seen in row r.
    std::vector<int> marker(static_cast<std::size_t>(ndofs), -1);

    for (int r = 0; r < ndofs; r++)
    {
        std::int64_t count = 0;
        for (auto k = dofElPtr[r]; k < dofElPtr[r + 1]; k++)
        {
            const int *dofs = &ed[dofEl[k] * m];
            for (int j = 0; j < m; j++)
                if (marker[dofs[j]] != r)
                {
                    marker[dofs[j]] = r;
                    count++;
                }
        }
        K.row_ptr[r + 1] = K.row_ptr[r] + count;
    }

    K.col_idx.resize(static_cast<std::size_t>(K.row_ptr[ndofs]));
    std::fill(marker.begin(), marker.end(), -1);

    for (int r = 0; r < ndofs; r++)
    {
        auto pos = K.row_ptr[r];
        for (auto k = dofElPtr[r]; k < dofElPtr[r + 1]; k++)
        {
            const int *dofs = &ed[dofEl[k] * m];
            for (int j = 0; j < m; j++)
                if (marker[dofs[j]] != r)
                {
                    marker[dofs[j]] = r;
                    K.col_idx[pos++] = dofs[j];
                }
        }
        std::sort(K.col_idx.begin() + K.row_ptr[r], K.col_idx.begin() + K.row_ptr[r + 1]);
    }

    K.values.assign(K.col_idx.size(), 0.0);
    return K;
}

bool csr_add(CsrMatrix &K, int n, const int *dofs, const double *Ke)
{
    bool complete = true;

    for (int i = 0; i < n; i++)
    {
        std::int64_t r = dofs[i] - 1;
        if (r < 0 || r >= K.rows)
        {
            complete = false;
            continue;
        }

        const int *begin = K.col_idx.data() + K.row_ptr[r];
        const int *end = K.col_idx.data() + K.row_ptr[r + 1];
        const double *Kei = Ke + static_cast<std::int64_t>(n) * i;

        for (int j = 0; j < n; j++)
        {
            int c = dofs[j] - 1;
            const int *it = std::lower_bound(begin, end, c);
            if (it != end && *it == c)
                K.values[it - K.col_idx.data()] += Kei[j];
            else
                complete = false;
        }
    }

    return complete;
}

namespace {

void assemble(const IntRowVec &edofRow, CsrMatrix &K, const Matrix &Ke)
{
    auto n = edofRow.size();
    if (Ke.rows() != n || Ke.cols() != n)
        throw std::invalid_argument("csr_assem: Ke must be " + std::to_string(n) + " x " + std::to_string(n) +
                                    " for an edof row with " + std::to_string(n) + " dofs.");

    // Row-major copy of Ke for csr_add
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> KeRow = Ke;
    IntRowVec dofs = edofRow;

    if (!csr_add(K, static_cast<int>(n), dofs.data(), KeRow.data()))
        throw std::invalid_argument("csr_assem: the element dofs are not part of the matrix pattern.");
}

} // namespace

void csr_assem(const IntRowVec &edofRow, CsrMatrix &K, const Matrix &Ke)
{
    assemble(edofRow, K, Ke);
}

void csr_assem(const IntRowVec &edofRow, CsrMatrix &K, const Matrix &Ke, ColVec &f, const ColVec &fe)
{
    assemble(edofRow, K, Ke);

    for (Eigen::Index i = 0; i < fe.size(); i++)
        f(edofRow(i) - 1) += fe(i);
}

CsrPrescribed csr_apply_bc(CsrMatrix &K, ColVec &f, const IntColVec &bcDofs, const ColVec &bcVals)
{
    if (bcDofs.size() != bcVals.size())
        throw std::invalid_argument("csr_apply_bc: bcDofs and bcVals must have the same size.");
    if (f.size() != K.rows)
        throw std::invalid_argument("csr_apply_bc: f must have one entry per row of K.");

    auto nP = bcDofs.size();

    // Index into bcDofs of each prescribed row, -1 for free rows
    std::vector<Eigen::Index> prescribed(static_cast<std::size_t>(K.rows), -1);
    std::vector<std::int64_t> diag(static_cast<std::size_t>(nP));

    for (Eigen::Index i = 0; i < nP; i++)
    {
        std::int64_t r = bcDofs(i) - 1;
        if (r < 0 || r >= K.rows)
            throw std::invalid_argument("csr_apply_bc: prescribed dof " + std::to_string(bcDofs(i)) +
                                        " is outside the matrix.");
        if (prescribed[r] >= 0)
            throw std::invalid_argument("csr_apply_bc: dof " + std::to_string(bcDofs(i)) +
                                        " is prescribed more than once.");
        diag[i] = K.find(r, static_cast<int>(r));
        if (diag[i] < 0)
            throw std::invalid_argument("csr_apply_bc: prescribed dof " + std::to_string(bcDofs(i)) +
                                        " has no diagonal entry in the matrix pattern.");
        prescribed[r] = i;
    }

    // Keep the original rows and loads of the prescribed dofs for the reactions
    CsrPrescribed bc;
    bc.dofs = bcDofs;
    bc.values = bcVals;
    bc.f.resize(nP);
    bc.rows.rows = nP;
    bc.rows.cols = K.cols;
    bc.rows.row_ptr.assign(static_cast<std::size_t>(nP) + 1, 0);

    for (Eigen::Index i = 0; i < nP; i++)
    {
        std::int64_t r = bcDofs(i) - 1;
        bc.rows.row_ptr[i + 1] = bc.rows.row_ptr[i] + (K.row_ptr[r + 1] - K.row_ptr[r]);
        bc.rows.col_idx.insert(bc.rows.col_idx.end(), K.col_idx.begin() + K.row_ptr[r],
                               K.col_idx.begin() + K.row_ptr[r + 1]);
        bc.rows.values.insert(bc.rows.values.end(), K.values.begin() + K.row_ptr[r],
                              K.values.begin() + K.row_ptr[r + 1]);
        bc.f(i) = f(r);
    }

    // Move the known values to the right-hand side and zero the prescribed columns (free rows),
    // zero the prescribed rows except for the diagonal.
    for (std::int64_t r = 0; r < K.rows; r++)
    {
        if (prescribed[r] >= 0)
        {
            for (auto k = K.row_ptr[r]; k < K.row_ptr[r + 1]; k++)
                if (K.col_idx[k] != r)
                    K.values[k] = 0.0;
        }
        else
        {
            for (auto k = K.row_ptr[r]; k < K.row_ptr[r + 1]; k++)
            {
                auto p = prescribed[K.col_idx[k]];
                if (p >= 0)
                {
                    f(r) -= K.values[k] * bcVals(p);
                    K.values[k] = 0.0;
                }
            }
        }
    }

    for (Eigen::Index i = 0; i < nP; i++)
    {
        double &d = K.values[diag[i]];
        if (d == 0.0)
            d = 1.0;
        f(bcDofs(i) - 1) = d * bcVals(i);
    }

    return bc;
}

CsrPrescribed csr_apply_bc(CsrMatrix &K, ColVec &f, const IntColVec &bcDofs)
{
    return csr_apply_bc(K, f, bcDofs, ColVec::Zero(bcDofs.size()));
}

ColVec csr_reactions(const CsrPrescribed &bc, const ColVec &a)
{
    if (a.size() != bc.rows.cols)
        throw std::invalid_argument("csr_reactions: a must have one entry per column of K.");

    ColVec Q = ColVec::Zero(a.size());
    for (Eigen::Index i = 0; i < bc.dofs.size(); i++)
    {
        double s = 0.0;
        for (auto k = bc.rows.row_ptr[i]; k < bc.rows.row_ptr[i + 1]; k++)
            s += bc.rows.values[k] * a(bc.rows.col_idx[k]);
        Q(bc.dofs(i) - 1) = s - bc.f(i);
    }
    return Q;
}

SpMatrix csr_to_sparse(const CsrMatrix &K)
{
    Eigen::SparseMatrix<double, Eigen::RowMajor> A(K.rows, K.cols);

    Eigen::VectorXi rowNnz(K.rows);
    for (std::int64_t r = 0; r < K.rows; r++)
        rowNnz(r) = static_cast<int>(K.row_ptr[r + 1] - K.row_ptr[r]);
    A.reserve(rowNnz);

    for (std::int64_t r = 0; r < K.rows; r++)
        for (auto k = K.row_ptr[r]; k < K.row_ptr[r + 1]; k++)
            A.insert(r, K.col_idx[k]) = K.values[k];

    A.makeCompressed();
    return SpMatrix(A);
}

} // namespace calfem
