//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

// Solid elements, ported from calfem-python (core.py).

#include <calfem/elements/solid.h>

#include <calfem/kernels/soli8.h>

#include "detail/log.h"

#include <Eigen/Core>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace calfem {

using namespace detail;

namespace {

int integrationRule(const RowVec &ep, const char *caller)
{
    int ir = static_cast<int>(std::lround(ep(0)));
    if (kernels::soli8_ngp(ir) == 0)
        throw std::invalid_argument(std::string(caller) + ": the integration rule ir must be 1, 2 or 3.");
    return ir;
}

void brickCoords(const RowVec &ex, const RowVec &ey, const RowVec &ez, double xe[24])
{
    for (int k = 0; k < 8; k++)
    {
        xe[3 * k] = ex(k);
        xe[3 * k + 1] = ey(k);
        xe[3 * k + 2] = ez(k);
    }
}

void materialArray(const Matrix &D, double Dr[36])
{
    for (int r = 0; r < 6; r++)
        for (int c = 0; c < 6; c++)
            Dr[6 * r + c] = D(r, c);
}

void checkJacobian(double detJ, const char *caller)
{
    if (detJ < 10.0 * std::numeric_limits<double>::epsilon())
        logMessage(std::string(caller) + ": warning, Jacobian determinant is zero or negative.");
}

} // namespace

std::tuple<Matrix, ColVec> soli8e(const RowVec &ex, const RowVec &ey, const RowVec &ez, const RowVec &ep,
                                  const Matrix &D, const RowVec &eq)
{
    int ir = integrationRule(ep, "soli8e");

    double xe[24], Dr[36], b[3] = {eq(0), eq(1), eq(2)};
    brickCoords(ex, ey, ez, xe);
    materialArray(D, Dr);

    Eigen::Matrix<double, 24, 24, Eigen::RowMajor> Ke;
    ColVec fe(24);
    checkJacobian(kernels::soli8e(xe, Dr, ir, Ke.data(), b, fe.data()), "soli8e");

    return {Matrix(Ke), fe};
}

Matrix soli8e(const RowVec &ex, const RowVec &ey, const RowVec &ez, const RowVec &ep, const Matrix &D)
{
    int ir = integrationRule(ep, "soli8e");

    double xe[24], Dr[36];
    brickCoords(ex, ey, ez, xe);
    materialArray(D, Dr);

    Eigen::Matrix<double, 24, 24, Eigen::RowMajor> Ke;
    checkJacobian(kernels::soli8e(xe, Dr, ir, Ke.data()), "soli8e");

    return Matrix(Ke);
}

std::tuple<Matrix, Matrix, Matrix> soli8s(const RowVec &ex, const RowVec &ey, const RowVec &ez, const RowVec &ep,
                                          const Matrix &D, const RowVec &ed)
{
    int ir = integrationRule(ep, "soli8s");
    int ngp = kernels::soli8_ngp(ir);

    double xe[24], Dr[36], u[24];
    brickCoords(ex, ey, ez, xe);
    materialArray(D, Dr);
    for (int i = 0; i < 24; i++)
        u[i] = ed(i);

    using RowMajor = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    RowMajor et(ngp, 6), es(ngp, 6), eci(ngp, 3);
    checkJacobian(kernels::soli8s(xe, Dr, ir, u, et.data(), es.data(), eci.data()), "soli8s");

    return {Matrix(et), Matrix(es), Matrix(eci)};
}

} // namespace calfem
