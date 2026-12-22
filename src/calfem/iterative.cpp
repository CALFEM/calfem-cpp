//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

#include <calfem/iterative.h>
#include <calfem/kernels/soli8.h>
#include <calfem/solvers.h>

#include "detail/log.h"
#include "detail/soli8_mesh.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace calfem {

using detail::lastError;
using detail::logError;

// ---- Vector kernels ----

void spmv(const CsrMatrix &A, const double *x, double *y)
{
    const std::int64_t *rowPtr = A.row_ptr.data();
    const int *col = A.col_idx.data();
    const double *val = A.values.data();

    for (std::int64_t r = 0; r < A.rows; r++)
    {
        double s = 0.0;
        for (std::int64_t k = rowPtr[r]; k < rowPtr[r + 1]; k++)
            s += val[k] * x[col[k]];
        y[r] = s;
    }
}

double dot(std::int64_t n, const double *x, const double *y)
{
    double s = 0.0;
    for (std::int64_t i = 0; i < n; i++)
        s += x[i] * y[i];
    return s;
}

double norm(std::int64_t n, const double *x)
{
    return std::sqrt(dot(n, x, x));
}

void axpy(std::int64_t n, double a, const double *x, double *y)
{
    for (std::int64_t i = 0; i < n; i++)
        y[i] += a * x[i];
}

void xpby(std::int64_t n, const double *x, double b, double *y)
{
    for (std::int64_t i = 0; i < n; i++)
        y[i] = x[i] + b * y[i];
}

void vmul(std::int64_t n, const double *d, const double *x, double *y)
{
    for (std::int64_t i = 0; i < n; i++)
        y[i] = d[i] * x[i];
}

// ---- CsrOperator ----

CsrOperator::CsrOperator(const CsrMatrix &K) : m_K(K)
{
    if (K.rows != K.cols)
        throw std::invalid_argument("CsrOperator: K must be square (" + std::to_string(K.rows) + " x " +
                                    std::to_string(K.cols) + ").");
}

std::int64_t CsrOperator::size() const
{
    return m_K.rows;
}

void CsrOperator::apply(const double *x, double *y) const
{
    spmv(m_K, x, y);
}

void CsrOperator::diagonal(double *d) const
{
    for (std::int64_t r = 0; r < m_K.rows; r++)
    {
        std::int64_t k = m_K.find(r, static_cast<int>(r));
        d[r] = k >= 0 ? m_K.values[k] : 0.0;
    }
}

// ---- Soli8Operator ----

Soli8Operator::Soli8Operator(const Matrix &coords, const IntMatrix &topo, const IntMatrix &edof, const Matrix &D,
                             int ir, int ndofs)
{
    const std::string caller = "Soli8Operator";
    detail::Soli8Mesh mesh = detail::make_soli8_mesh(caller, coords, topo, edof, D, ir, ndofs);

    m_ndofs = mesh.ndofs;
    m_nel = mesh.nel;
    m_ir = mesh.ir;
    m_coords = std::move(mesh.coords);
    m_topo = std::move(mesh.topo);
    m_edof = std::move(mesh.edof);
    std::copy(mesh.D, mesh.D + 36, m_D);

    // Diagonal of the unconstrained K, also checks the element geometry
    m_diag.assign(static_cast<std::size_t>(m_ndofs), 0.0);
    m_prescribed.assign(static_cast<std::size_t>(m_ndofs), 0);
    for (std::int64_t e = 0; e < m_nel; e++)
    {
        double xe[24], de[24];
        for (int a = 0; a < 8; a++)
            for (int c = 0; c < 3; c++)
                xe[3 * a + c] = m_coords[3 * m_topo[8 * e + a] + c];

        if (kernels::soli8_diag(xe, m_D, m_ir, de) <= 0.0)
            throw std::invalid_argument(caller + ": element row " + std::to_string(e + 1) +
                                        " has a non-positive Jacobian determinant (distorted or wrongly numbered).");

        for (int i = 0; i < 24; i++)
            m_diag[m_edof[24 * e + i]] += de[i];
    }
}

Soli8Operator::Soli8Operator(const BoxMesh &mesh, const Matrix &D, int ir)
    : Soli8Operator(mesh.coords, mesh.topo, mesh.edof, D, ir, static_cast<int>(mesh.dofs.size()))
{
}

std::int64_t Soli8Operator::size() const
{
    return m_ndofs;
}

std::int64_t Soli8Operator::elements() const
{
    return m_nel;
}

void Soli8Operator::product(const double *x, double *y, bool constrained) const
{
    for (std::int64_t i = 0; i < m_ndofs; i++)
        y[i] = 0.0;

    const char *prescribed = m_prescribed.data();

    for (std::int64_t e = 0; e < m_nel; e++)
    {
        const int *nodes = &m_topo[8 * e];
        const int *dofs = &m_edof[24 * e];

        double xe[24], ue[24], ye[24];
        for (int a = 0; a < 8; a++)
            for (int c = 0; c < 3; c++)
                xe[3 * a + c] = m_coords[3 * nodes[a] + c];

        // Constrained: the columns of the prescribed dofs are zero
        for (int i = 0; i < 24; i++)
            ue[i] = (constrained && prescribed[dofs[i]]) ? 0.0 : x[dofs[i]];

        kernels::soli8_apply(xe, m_D, m_ir, ue, ye);

        for (int i = 0; i < 24; i++)
            y[dofs[i]] += ye[i];
    }

    // Constrained: the rows of the prescribed dofs hold only the diagonal
    if (constrained)
        for (int d : m_bcDofs)
            y[d] = m_diag[d] * x[d];
}

void Soli8Operator::apply(const double *x, double *y) const
{
    product(x, y, true);
}

void Soli8Operator::apply_unconstrained(const double *x, double *y) const
{
    product(x, y, false);
}

void Soli8Operator::diagonal(double *d) const
{
    // Constraining keeps the diagonal (a zero diagonal at a prescribed dof becomes 1)
    for (std::int64_t i = 0; i < m_ndofs; i++)
        d[i] = (m_prescribed[i] && m_diag[i] == 0.0) ? 1.0 : m_diag[i];
}

void Soli8Operator::apply_bc(ColVec &f, const IntColVec &bcDofs, const ColVec &bcVals)
{
    const std::string caller = "Soli8Operator::apply_bc";

    if (f.size() != m_ndofs)
        throw std::invalid_argument(caller + ": f has " + std::to_string(f.size()) + " rows, expected " +
                                    std::to_string(m_ndofs) + ".");
    if (bcVals.size() != bcDofs.size())
        throw std::invalid_argument(caller + ": bcDofs and bcVals must have the same size (" +
                                    std::to_string(bcDofs.size()) + " and " + std::to_string(bcVals.size()) + ").");

    std::vector<char> prescribed(static_cast<std::size_t>(m_ndofs), 0);
    std::vector<int> dofs(static_cast<std::size_t>(bcDofs.size()));
    for (Eigen::Index i = 0; i < bcDofs.size(); i++)
    {
        int dof = bcDofs(i);
        if (dof < 1 || dof > m_ndofs)
            throw std::invalid_argument(caller + ": prescribed dof " + std::to_string(dof) + " is outside 1.." +
                                        std::to_string(m_ndofs) + ".");
        if (prescribed[dof - 1])
            throw std::invalid_argument(caller + ": dof " + std::to_string(dof) + " is prescribed more than once.");
        prescribed[dof - 1] = 1;
        dofs[i] = dof - 1;
    }

    // f -= K(:, p) bcVals with the unconstrained K
    std::vector<double> ap(static_cast<std::size_t>(m_ndofs), 0.0), kap(static_cast<std::size_t>(m_ndofs));
    for (Eigen::Index i = 0; i < bcDofs.size(); i++)
        ap[dofs[i]] = bcVals(i);
    apply_unconstrained(ap.data(), kap.data());
    for (std::int64_t i = 0; i < m_ndofs; i++)
        f(i) -= kap[i];

    m_prescribed = std::move(prescribed);
    m_bcDofs = std::move(dofs);

    // f(p) = K(p, p) bcVals, with the diagonal the constrained operator uses
    for (Eigen::Index i = 0; i < bcDofs.size(); i++)
    {
        int d = m_bcDofs[i];
        double kpp = m_diag[d] != 0.0 ? m_diag[d] : 1.0;
        f(d) = kpp * bcVals(i);
    }
}

void Soli8Operator::apply_bc(ColVec &f, const IntColVec &bcDofs)
{
    apply_bc(f, bcDofs, ColVec::Zero(bcDofs.size()));
}

ColVec Soli8Operator::reactions(const ColVec &a, const ColVec &f) const
{
    if (a.size() != m_ndofs || f.size() != m_ndofs)
        throw std::invalid_argument("Soli8Operator::reactions: a and f must have " + std::to_string(m_ndofs) +
                                    " rows.");

    ColVec Ka(m_ndofs);
    apply_unconstrained(a.data(), Ka.data());

    ColVec Q = ColVec::Zero(m_ndofs);
    for (int d : m_bcDofs)
        Q(d) = Ka(d) - f(d);
    return Q;
}

// ---- Preconditioned conjugate gradients ----

CgResult pcg(const LinearOperator &A, const double *b, double *x, const CgOptions &options)
{
    const std::int64_t n = A.size();
    const auto un = static_cast<std::size_t>(n);
    CgResult result;

    double bnorm = norm(n, b);
    if (bnorm == 0.0)
    {
        for (std::int64_t i = 0; i < n; i++)
            x[i] = 0.0;
        result.converged = true;
        return result;
    }

    // Jacobi preconditioner: z = dinv .* r
    std::vector<double> dinv(un, 1.0);
    if (options.precondition)
    {
        A.diagonal(dinv.data());
        for (std::int64_t i = 0; i < n; i++)
        {
            if (!(dinv[i] > 0.0))
            {
                result.breakdown = true;
                result.residual = 1.0;
                return result;
            }
            dinv[i] = 1.0 / dinv[i];
        }
    }

    std::vector<double> r(un), z(un), p(un), q(un);

    // r = b - A x
    A.apply(x, q.data());
    for (std::int64_t i = 0; i < n; i++)
        r[i] = b[i] - q[i];

    double tol = options.tol * bnorm;
    double rnorm = norm(n, r.data());
    int maxIter = options.max_iter > 0 ? options.max_iter : static_cast<int>(std::min<std::int64_t>(n, 1 << 30));

    vmul(n, dinv.data(), r.data(), z.data());
    p = z;
    double rz = dot(n, r.data(), z.data());

    while (rnorm > tol && result.iterations < maxIter)
    {
        A.apply(p.data(), q.data());
        double pq = dot(n, p.data(), q.data());
        if (!(pq > 0.0))
        {
            result.breakdown = true;
            break;
        }

        double alpha = rz / pq;
        axpy(n, alpha, p.data(), x);
        axpy(n, -alpha, q.data(), r.data());
        result.iterations++;

        rnorm = norm(n, r.data());
        if (rnorm <= tol)
            break;

        vmul(n, dinv.data(), r.data(), z.data());
        double rzNew = dot(n, r.data(), z.data());
        xpby(n, z.data(), rzNew / rz, p.data());
        rz = rzNew;
    }

    result.residual = rnorm / bnorm;
    result.converged = !result.breakdown && rnorm <= tol;
    return result;
}

std::tuple<ColVec, CgResult> pcg(const LinearOperator &A, const ColVec &b, const CgOptions &options)
{
    if (b.size() != A.size())
    {
        logError("pcg: b has " + std::to_string(b.size()) + " rows, expected " + std::to_string(A.size()) + ".");
        throw SolverError(lastError());
    }

    ColVec x = ColVec::Zero(b.size());
    CgResult info = pcg(A, b.data(), x.data(), options);

    if (info.breakdown)
    {
        logError("pcg: the matrix (or its diagonal) is not positive definite (after " +
                 std::to_string(info.iterations) + " iterations).");
        throw SolverError(lastError());
    }
    if (!info.converged)
    {
        logError("pcg: no convergence after " + std::to_string(info.iterations) + " iterations (relative residual " +
                 std::to_string(info.residual) + ", tolerance " + std::to_string(options.tol) + ").");
        throw SolverError(lastError());
    }
    return {x, info};
}

std::tuple<ColVec, CgResult> pcg(const CsrMatrix &K, const ColVec &b, const CgOptions &options)
{
    if (K.rows != K.cols)
    {
        logError("pcg: K must be square (" + std::to_string(K.rows) + " x " + std::to_string(K.cols) + ").");
        throw SolverError(lastError());
    }
    return pcg(CsrOperator(K), b, options);
}

} // namespace calfem
