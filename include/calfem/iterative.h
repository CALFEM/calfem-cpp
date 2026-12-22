//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

// Iterative solution of large FE systems: the Jacobi-preconditioned conjugate gradient method
// built from small, explicit kernels.
//
// CG only needs a few operations: the matrix-vector product (spmv, or a matrix-free operator),
// dot products, axpy-type vector updates and the preconditioner. They are written out here on
// plain arrays, instead of using Eigen's ConjugateGradient, because they are exactly the parts
// that an OpenMP, MPI or GPU version replaces: a parallel row loop in spmv, a reduction in dot
// (MPI_Allreduce), a halo exchange before spmv.
//
// The operator behind CG is a LinearOperator:
//
//   CsrOperator     an assembled CsrMatrix (calfem/csr.h), boundary conditions applied with
//                   csr_apply_bc
//   Soli8Operator   matrix-free K x for a mesh of 8-node bricks (soli8e): the element products
//                   are recomputed from the coordinates in every application, so K is never
//                   assembled
//
// Assembled:
//
//   CsrMatrix K = csr_pattern(edof, ndofs);
//   ... csr_assem(edof.row(e), K, Ke) for every element ...
//   ColVec fsys = f;
//   auto bc = csr_apply_bc(K, fsys, bcDofs, bcVals);
//   auto [a, info] = pcg(K, fsys);
//   ColVec Q = csr_reactions(bc, a);
//
// Matrix-free:
//
//   Soli8Operator K(mesh, D, 2);
//   ColVec fsys = f;
//   K.apply_bc(fsys, bcDofs, bcVals);
//   auto [a, info] = pcg(K, fsys);
//   ColVec Q = K.reactions(a, f);
//
// Both give the same constrained system, so the results agree to the CG tolerance.

#pragma once

#include <calfem/csr.h>
#include <calfem/structured_mesh.h>
#include <calfem/types.h>

#include <cstdint>
#include <tuple>
#include <vector>

namespace calfem {

// ---- Vector kernels ----
//
// Plain loops over n entries; x and y must not overlap (except where noted).

void spmv(const CsrMatrix &A, const double *x, double *y);             // y = A x
double dot(std::int64_t n, const double *x, const double *y);          // x . y
double norm(std::int64_t n, const double *x);                          // sqrt(x . x)
void axpy(std::int64_t n, double a, const double *x, double *y);       // y = y + a x
void xpby(std::int64_t n, const double *x, double b, double *y);       // y = x + b y
void vmul(std::int64_t n, const double *d, const double *x, double *y); // y = d .* x (y may be x)

// ---- Linear operators ----
//
// A square, symmetric operator for CG: its size, the product y = A x and its diagonal (for the
// Jacobi preconditioner). x and y have size() entries and must not overlap.

class LinearOperator {
public:
    virtual ~LinearOperator() = default;

    virtual std::int64_t size() const = 0;
    virtual void apply(const double *x, double *y) const = 0;
    virtual void diagonal(double *d) const = 0;
};

// An assembled CsrMatrix. It refers to K, which must outlive the operator. Throws
// std::invalid_argument if K is not square.
class CsrOperator : public LinearOperator {
public:
    explicit CsrOperator(const CsrMatrix &K);

    std::int64_t size() const override;
    void apply(const double *x, double *y) const override;
    void diagonal(double *d) const override;

private:
    const CsrMatrix &m_K;
};

// Matrix-free stiffness operator of a mesh of 8-node bricks with one material, the matrix that
// assembling soli8e(ex, ey, ez, [ir], D) of every element would give.
//
//   Soli8Operator K(coords, topo, edof, D, ir, ndofs);
//   Soli8Operator K(mesh, D, ir);              // BoxMesh with 3 dofs per node
//
// coords is nnodes x 3, topo nel x 8 (1-based nodes, CALFEM brick order), edof nel x 24 (1-based
// dofs, x, y, z of each node in topo order), D the 6 x 6 material matrix (hooke with ptype 4),
// ir the Gauss rule (1, 2 or 3). With ndofs = 0 the largest dof in edof is used. The input is
// copied. Throws std::invalid_argument for inconsistent sizes, nodes or dofs out of range, an
// unsupported ir, or an element with a non-positive Jacobian determinant.
//
// apply_bc(f, bcDofs, bcVals) constrains the operator exactly as csr_apply_bc does with an
// assembled K (rows and columns of the prescribed dofs replaced by their diagonal entry) and
// modifies f in the same way. It replaces earlier constraints. reactions(a, f) gives K a - f at
// the prescribed dofs with the unconstrained K and the original f (zero at the free dofs), as
// csr_reactions does. apply_unconstrained(x, y) is the product with the unconstrained K.
//
// apply() is const and does not modify the operator, so it can be called from several threads.
class Soli8Operator : public LinearOperator {
public:
    Soli8Operator(const Matrix &coords, const IntMatrix &topo, const IntMatrix &edof, const Matrix &D, int ir = 2,
                  int ndofs = 0);
    Soli8Operator(const BoxMesh &mesh, const Matrix &D, int ir = 2);

    std::int64_t size() const override;
    void apply(const double *x, double *y) const override;
    void diagonal(double *d) const override;

    void apply_unconstrained(const double *x, double *y) const;

    void apply_bc(ColVec &f, const IntColVec &bcDofs, const ColVec &bcVals);
    void apply_bc(ColVec &f, const IntColVec &bcDofs); // prescribed values zero

    ColVec reactions(const ColVec &a, const ColVec &f) const;

    std::int64_t elements() const;

private:
    void product(const double *x, double *y, bool constrained) const;

    std::int64_t m_ndofs = 0;
    std::int64_t m_nel = 0;
    int m_ir = 2;
    std::vector<double> m_coords;   // nnodes * 3
    std::vector<int> m_topo;        // nel * 8, zero-based
    std::vector<int> m_edof;        // nel * 24, zero-based
    double m_D[36] = {};            // row-major
    std::vector<double> m_diag;     // diagonal of the unconstrained K
    std::vector<char> m_prescribed; // 1 for a prescribed dof
    std::vector<int> m_bcDofs;      // prescribed dofs, zero-based
};

// ---- Preconditioned conjugate gradients ----
//
//   info = pcg(A, b, x, options)          raw arrays, x holds the start vector and the solution
//   auto [x, info] = pcg(A, b, options)   start vector zero, throws SolverError if CG fails
//   auto [x, info] = pcg(K, b, options)   CsrMatrix K
//
// Solves A x = b for a symmetric positive definite A with the Jacobi preconditioner (the inverse
// of the diagonal of A; options.precondition = false for plain CG). Iterates until
// ||r|| <= tol ||b||, with the residual r = b - A x updated recursively, or max_iter iterations
// (0: the size of A). A zero b gives x = 0.
//
// The raw-array form does not throw: info.converged is false if the iteration limit is reached
// and info.breakdown is true if A (or the preconditioner) turned out not to be positive
// definite (p . A p <= 0, a non-positive diagonal entry), e.g. for an unsupported structure.
struct CgOptions {
    double tol = 1e-8;        // relative residual
    int max_iter = 0;         // 0: size of A
    bool precondition = true; // Jacobi
};

struct CgResult {
    int iterations = 0;
    double residual = 0.0; // ||r|| / ||b|| at the end
    bool converged = false;
    bool breakdown = false;
};

CgResult pcg(const LinearOperator &A, const double *b, double *x, const CgOptions &options = CgOptions());
std::tuple<ColVec, CgResult> pcg(const LinearOperator &A, const ColVec &b, const CgOptions &options = CgOptions());
std::tuple<ColVec, CgResult> pcg(const CsrMatrix &K, const ColVec &b, const CgOptions &options = CgOptions());

} // namespace calfem
