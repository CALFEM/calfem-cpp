//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

// Allocation-free kernels for the 8-node isoparametric brick (soli8e/soli8s).
//
// These are the computational cores of soli8e and soli8s (calfem/elements/solid.h), written for
// high-performance loops over many elements: plain arrays, fixed sizes, no heap allocation, no
// logging and no exceptions (see calfem/kernels/config.h). soli8e and soli8s call them, so both
// give the same results.
//
// Array layouts (all row-major):
//
//   xe[24]    node coordinates, node by node: [x1, y1, z1, x2, y2, z2, ...] (CALFEM node order)
//   D[36]     6 x 6 material matrix (hooke with ptype 4), D[6 * r + c]
//   Ke[576]   24 x 24 element stiffness matrix, Ke[24 * i + j]
//   eq[3]     body force per unit volume [bx, by, bz]
//   fe[24]    element load vector
//   ed[24]    element displacements [ux1, uy1, uz1, ux2, ...]
//   et, es    strains and stresses at the Gauss points, 6 per point [xx, yy, zz, xy, xz, yz]
//             (engineering shear strains), et[6 * g + r]
//   eci       Gauss point coordinates, 3 per point, eci[3 * g + c]
//
// ir is the number of Gauss points per direction (1, 2 or 3); the kernels do not check it:
// with any other value they integrate nothing and return 0. The Gauss points, weights and
// their order are those of CALFEM (calfem-python).
//
// The kernels return the smallest Jacobian determinant over the Gauss points. A value that is
// zero or negative indicates a distorted (or wrongly numbered) element; the results are then
// meaningless. It is up to the caller to check and report this.

#pragma once

#include <calfem/kernels/config.h>

namespace calfem::kernels {

constexpr int soli8_nodes = 8;
constexpr int soli8_dofs = 24;

// Number of Gauss points of the ir x ir x ir rule (0 for an unsupported ir)
CALFEM_HOST_DEVICE inline int soli8_ngp(int ir)
{
    return (ir >= 1 && ir <= 3) ? ir * ir * ir : 0;
}

// Gauss point g (0 <= g < soli8_ngp(ir)) of the ir x ir x ir rule: local coordinates and weight.
CALFEM_HOST_DEVICE inline void soli8_gauss_point(int ir, int g, double &xsi, double &eta, double &zet, double &w)
{
    // CALFEM's (truncated) constants, as in detail/gauss.h
    const double g2 = 0.577350269189626;
    const double g3 = 0.774596669241483;
    const double w3a = 0.555555555555555;
    const double w3b = 0.888888888888888;

    if (ir == 1)
    {
        xsi = eta = zet = 0.0;
        w = 8.0;
    }
    else if (ir == 2)
    {
        // Same order as the brick nodes: counter-clockwise at zeta = -1, then at zeta = +1
        const double sx[8] = {-1, 1, 1, -1, -1, 1, 1, -1};
        const double sy[8] = {-1, -1, 1, 1, -1, -1, 1, 1};
        xsi = sx[g] * g2;
        eta = sy[g] * g2;
        zet = (g < 4 ? -1.0 : 1.0) * g2;
        w = 1.0;
    }
    else
    {
        // xsi fastest, zeta slowest
        const double p[3] = {-g3, 0.0, g3};
        const double pw[3] = {w3a, w3b, w3a};
        int i = g % 3, j = (g / 3) % 3, k = g / 9;
        xsi = p[i];
        eta = p[j];
        zet = p[k];
        w = pw[i] * pw[j] * pw[k];
    }
}

// Shape functions N[8] at (xsi, eta, zet)
CALFEM_HOST_DEVICE inline void brick8_shape(double xsi, double eta, double zet, double N[8])
{
    N[0] = (1 - xsi) * (1 - eta) * (1 - zet) / 8.0;
    N[1] = (1 + xsi) * (1 - eta) * (1 - zet) / 8.0;
    N[2] = (1 + xsi) * (1 + eta) * (1 - zet) / 8.0;
    N[3] = (1 - xsi) * (1 + eta) * (1 - zet) / 8.0;
    N[4] = (1 - xsi) * (1 - eta) * (1 + zet) / 8.0;
    N[5] = (1 + xsi) * (1 - eta) * (1 + zet) / 8.0;
    N[6] = (1 + xsi) * (1 + eta) * (1 + zet) / 8.0;
    N[7] = (1 - xsi) * (1 + eta) * (1 + zet) / 8.0;
}

// Shape function derivatives with respect to (xsi, eta, zet): dNr[d][k]
CALFEM_HOST_DEVICE inline void brick8_dshape(double xsi, double eta, double zet, double dNr[3][8])
{
    const double sx[8] = {-1, 1, 1, -1, -1, 1, 1, -1};
    const double sy[8] = {-1, -1, 1, 1, -1, -1, 1, 1};
    const double sz[8] = {-1, -1, -1, -1, 1, 1, 1, 1};

    for (int k = 0; k < 8; k++)
    {
        double fx = 1 + sx[k] * xsi, fy = 1 + sy[k] * eta, fz = 1 + sz[k] * zet;
        dNr[0][k] = sx[k] * fy * fz / 8.0;
        dNr[1][k] = sy[k] * fx * fz / 8.0;
        dNr[2][k] = sz[k] * fx * fy / 8.0;
    }
}

// Global shape function derivatives dNx[d][k] (d = x, y, z) at (xsi, eta, zet). Returns the
// Jacobian determinant; dNx is not meaningful when it is zero.
CALFEM_HOST_DEVICE inline double brick8_gradients(const double xe[24], double xsi, double eta, double zet,
                                                  double dNx[3][8])
{
    double dNr[3][8];
    brick8_dshape(xsi, eta, zet, dNr);

    // JT = dNr * coords (3 x 3), JT[r][c] = d(x_c)/d(xi_r)
    double JT[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (int r = 0; r < 3; r++)
        for (int k = 0; k < 8; k++)
            for (int c = 0; c < 3; c++)
                JT[r][c] += dNr[r][k] * xe[3 * k + c];

    double c00 = JT[1][1] * JT[2][2] - JT[1][2] * JT[2][1];
    double c01 = JT[1][2] * JT[2][0] - JT[1][0] * JT[2][2];
    double c02 = JT[1][0] * JT[2][1] - JT[1][1] * JT[2][0];
    double detJ = JT[0][0] * c00 + JT[0][1] * c01 + JT[0][2] * c02;

    double s = (detJ != 0.0) ? 1.0 / detJ : 0.0;

    // inv(JT) = adj(JT) / detJ
    double inv[3][3];
    inv[0][0] = c00 * s;
    inv[0][1] = (JT[0][2] * JT[2][1] - JT[0][1] * JT[2][2]) * s;
    inv[0][2] = (JT[0][1] * JT[1][2] - JT[0][2] * JT[1][1]) * s;
    inv[1][0] = c01 * s;
    inv[1][1] = (JT[0][0] * JT[2][2] - JT[0][2] * JT[2][0]) * s;
    inv[1][2] = (JT[0][2] * JT[1][0] - JT[0][0] * JT[1][2]) * s;
    inv[2][0] = c02 * s;
    inv[2][1] = (JT[0][1] * JT[2][0] - JT[0][0] * JT[2][1]) * s;
    inv[2][2] = (JT[0][0] * JT[1][1] - JT[0][1] * JT[1][0]) * s;

    for (int d = 0; d < 3; d++)
        for (int k = 0; k < 8; k++)
            dNx[d][k] = inv[d][0] * dNr[0][k] + inv[d][1] * dNr[1][k] + inv[d][2] * dNr[2][k];

    return detJ;
}

// Element stiffness matrix Ke = sum B^T D B detJ w and, when eq and fe are given, the load
// vector fe = sum N^T eq detJ w. Ke (and fe) are overwritten. Returns the smallest detJ.
//
// B is never formed: for node a the 6 x 3 block of B is
//
//   [ dx  0  0 ]
//   [  0 dy  0 ]
//   [  0  0 dz ]
//   [ dy dx  0 ]
//   [ dz  0 dx ]
//   [  0 dz dy ]
//
// so D * B_b and B_a^T (D * B_b) are computed from the three non-zeros per column.
CALFEM_HOST_DEVICE inline double soli8e(const double xe[24], const double D[36], int ir, double Ke[576],
                                        const double *eq = nullptr, double *fe = nullptr)
{
    for (int i = 0; i < 576; i++)
        Ke[i] = 0.0;
    if (fe)
        for (int i = 0; i < 24; i++)
            fe[i] = 0.0;

    int ngp = soli8_ngp(ir);
    double detMin = 0.0;

    for (int g = 0; g < ngp; g++)
    {
        double xsi, eta, zet, w;
        soli8_gauss_point(ir, g, xsi, eta, zet, w);

        double dNx[3][8];
        double detJ = brick8_gradients(xe, xsi, eta, zet, dNx);
        if (g == 0 || detJ < detMin)
            detMin = detJ;

        double dv = detJ * w;

        // DB[b][r][j] = (D * B_b)(r, j), scaled by detJ * w
        double DB[8][6][3];
        for (int b = 0; b < 8; b++)
        {
            double bx = dNx[0][b] * dv, by = dNx[1][b] * dv, bz = dNx[2][b] * dv;
            for (int r = 0; r < 6; r++)
            {
                const double *Dr = D + 6 * r;
                DB[b][r][0] = Dr[0] * bx + Dr[3] * by + Dr[4] * bz;
                DB[b][r][1] = Dr[1] * by + Dr[3] * bx + Dr[5] * bz;
                DB[b][r][2] = Dr[2] * bz + Dr[4] * bx + Dr[5] * by;
            }
        }

        for (int a = 0; a < 8; a++)
        {
            double ax = dNx[0][a], ay = dNx[1][a], az = dNx[2][a];
            for (int b = 0; b < 8; b++)
            {
                const double(*M)[3] = DB[b];
                double *K0 = Ke + 24 * (3 * a) + 3 * b;
                double *K1 = K0 + 24;
                double *K2 = K1 + 24;
                for (int j = 0; j < 3; j++)
                {
                    K0[j] += ax * M[0][j] + ay * M[3][j] + az * M[4][j];
                    K1[j] += ay * M[1][j] + ax * M[3][j] + az * M[5][j];
                    K2[j] += az * M[2][j] + ax * M[4][j] + ay * M[5][j];
                }
            }
        }

        if (eq && fe)
        {
            double N[8];
            brick8_shape(xsi, eta, zet, N);
            for (int k = 0; k < 8; k++)
                for (int c = 0; c < 3; c++)
                    fe[3 * k + c] += N[k] * eq[c] * dv;
        }
    }

    return detMin;
}

// Strains et and stresses es at the Gauss points from the element displacements ed, and (when
// eci is given) the Gauss point coordinates. et and es need room for 6 * soli8_ngp(ir) values,
// eci for 3 * soli8_ngp(ir). Returns the smallest detJ.
CALFEM_HOST_DEVICE inline double soli8s(const double xe[24], const double D[36], int ir, const double ed[24],
                                        double *et, double *es, double *eci = nullptr)
{
    int ngp = soli8_ngp(ir);
    double detMin = 0.0;

    for (int g = 0; g < ngp; g++)
    {
        double xsi, eta, zet, w;
        soli8_gauss_point(ir, g, xsi, eta, zet, w);

        double dNx[3][8];
        double detJ = brick8_gradients(xe, xsi, eta, zet, dNx);
        if (g == 0 || detJ < detMin)
            detMin = detJ;

        double e[6] = {0, 0, 0, 0, 0, 0};
        for (int k = 0; k < 8; k++)
        {
            double bx = dNx[0][k], by = dNx[1][k], bz = dNx[2][k];
            double ux = ed[3 * k], uy = ed[3 * k + 1], uz = ed[3 * k + 2];
            e[0] += bx * ux;
            e[1] += by * uy;
            e[2] += bz * uz;
            e[3] += by * ux + bx * uy;
            e[4] += bz * ux + bx * uz;
            e[5] += bz * uy + by * uz;
        }

        for (int r = 0; r < 6; r++)
        {
            et[6 * g + r] = e[r];
            double s = 0.0;
            for (int c = 0; c < 6; c++)
                s += D[6 * r + c] * e[c];
            es[6 * g + r] = s;
        }

        if (eci)
        {
            double N[8];
            brick8_shape(xsi, eta, zet, N);
            for (int c = 0; c < 3; c++)
            {
                double x = 0.0;
                for (int k = 0; k < 8; k++)
                    x += N[k] * xe[3 * k + c];
                eci[3 * g + c] = x;
            }
        }
    }

    return detMin;
}

// Matrix-free product ye = Ke ue, without forming Ke: at each Gauss point the strain B ue, the
// stress D B ue and its contribution B^T D B ue detJ w. Several times fewer operations than
// soli8e (no 24 x 24 matrix), so a matrix-free operator can redo it in every iteration. ye is
// overwritten.
// Returns the smallest detJ.
CALFEM_HOST_DEVICE inline double soli8_apply(const double xe[24], const double D[36], int ir, const double ue[24],
                                             double ye[24])
{
    for (int i = 0; i < 24; i++)
        ye[i] = 0.0;

    int ngp = soli8_ngp(ir);
    double detMin = 0.0;

    for (int g = 0; g < ngp; g++)
    {
        double xsi, eta, zet, w;
        soli8_gauss_point(ir, g, xsi, eta, zet, w);

        double dNx[3][8];
        double detJ = brick8_gradients(xe, xsi, eta, zet, dNx);
        if (g == 0 || detJ < detMin)
            detMin = detJ;

        double e[6] = {0, 0, 0, 0, 0, 0};
        for (int k = 0; k < 8; k++)
        {
            double bx = dNx[0][k], by = dNx[1][k], bz = dNx[2][k];
            double ux = ue[3 * k], uy = ue[3 * k + 1], uz = ue[3 * k + 2];
            e[0] += bx * ux;
            e[1] += by * uy;
            e[2] += bz * uz;
            e[3] += by * ux + bx * uy;
            e[4] += bz * ux + bx * uz;
            e[5] += bz * uy + by * uz;
        }

        double dv = detJ * w;
        double s[6];
        for (int r = 0; r < 6; r++)
        {
            double sr = 0.0;
            for (int c = 0; c < 6; c++)
                sr += D[6 * r + c] * e[c];
            s[r] = sr * dv;
        }

        for (int k = 0; k < 8; k++)
        {
            double bx = dNx[0][k], by = dNx[1][k], bz = dNx[2][k];
            ye[3 * k] += bx * s[0] + by * s[3] + bz * s[4];
            ye[3 * k + 1] += by * s[1] + bx * s[3] + bz * s[5];
            ye[3 * k + 2] += bz * s[2] + bx * s[4] + by * s[5];
        }
    }

    return detMin;
}

// Diagonal of Ke (de[i] = Ke[24 * i + i]) without forming Ke, e.g. for a Jacobi preconditioner
// with a matrix-free operator. de is overwritten. Returns the smallest detJ.
CALFEM_HOST_DEVICE inline double soli8_diag(const double xe[24], const double D[36], int ir, double de[24])
{
    for (int i = 0; i < 24; i++)
        de[i] = 0.0;

    // Strain components touched by u_x, u_y, u_z of a node (the non-zeros of a column of B_a)
    const int idx[3][3] = {{0, 3, 4}, {1, 3, 5}, {2, 4, 5}};

    int ngp = soli8_ngp(ir);
    double detMin = 0.0;

    for (int g = 0; g < ngp; g++)
    {
        double xsi, eta, zet, w;
        soli8_gauss_point(ir, g, xsi, eta, zet, w);

        double dNx[3][8];
        double detJ = brick8_gradients(xe, xsi, eta, zet, dNx);
        if (g == 0 || detJ < detMin)
            detMin = detJ;

        double dv = detJ * w;
        for (int k = 0; k < 8; k++)
        {
            double bx = dNx[0][k], by = dNx[1][k], bz = dNx[2][k];
            const double v[3][3] = {{bx, by, bz}, {by, bx, bz}, {bz, bx, by}};
            for (int c = 0; c < 3; c++)
            {
                double d = 0.0;
                for (int p = 0; p < 3; p++)
                    for (int q = 0; q < 3; q++)
                        d += v[c][p] * v[c][q] * D[6 * idx[c][p] + idx[c][q]];
                de[3 * k + c] += d * dv;
            }
        }
    }

    return detMin;
}

} // namespace calfem::kernels
