//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

#include <calfem/kernels/soli8.h>
#include <calfem/kernels/stress.h>
#include <calfem/postprocess.h>

#include "detail/soli8_mesh.h"

#include <stdexcept>
#include <string>

namespace calfem {

std::tuple<Matrix, ColVec> soli8_stresses(const Matrix &coords, const IntMatrix &topo, const IntMatrix &edof,
                                          const Matrix &D, int ir, const ColVec &a)
{
    const std::string caller = "soli8_stresses";
    // ndofs = a.size(): every dof in edof must index into a (0 would mean "largest dof in edof")
    if (a.size() == 0 && topo.rows() > 0)
        throw std::invalid_argument(caller + ": a is empty.");
    detail::Soli8Mesh m = detail::make_soli8_mesh(caller, coords, topo, edof, D, ir, static_cast<int>(a.size()));

    int ngp = kernels::soli8_ngp(ir);
    Matrix es(m.nel, 6);
    ColVec seff(m.nel);

    for (std::int64_t e = 0; e < m.nel; e++)
    {
        double xe[24], ed[24], et[6 * 27], s[6 * 27];
        m.element_coords(e, xe);
        for (int i = 0; i < 24; i++)
            ed[i] = a(m.edof[24 * e + i]);

        if (kernels::soli8s(xe, m.D, ir, ed, et, s) <= 0.0)
            throw std::invalid_argument(caller + ": element row " + std::to_string(e + 1) +
                                        " has a non-positive Jacobian determinant (distorted or wrongly numbered).");

        double mean[6] = {0, 0, 0, 0, 0, 0};
        for (int g = 0; g < ngp; g++)
            for (int r = 0; r < 6; r++)
                mean[r] += s[6 * g + r];
        for (int r = 0; r < 6; r++)
        {
            mean[r] /= ngp;
            es(e, r) = mean[r];
        }
        seff(e) = kernels::von_mises(mean);
    }

    return {es, seff};
}

std::tuple<Matrix, ColVec> soli8_stresses(const BoxMesh &mesh, const Matrix &D, int ir, const ColVec &a)
{
    return soli8_stresses(mesh.coords, mesh.topo, mesh.edof, D, ir, a);
}

Matrix nodal_values(const IntMatrix &dofs, const ColVec &a)
{
    Matrix u(dofs.rows(), dofs.cols());
    for (Eigen::Index n = 0; n < dofs.rows(); n++)
        for (Eigen::Index j = 0; j < dofs.cols(); j++)
        {
            int dof = dofs(n, j);
            if (dof < 1 || dof > a.size())
                throw std::invalid_argument("nodal_values: dof " + std::to_string(dof) + " is outside 1.." +
                                            std::to_string(a.size()) + ".");
            u(n, j) = a(dof - 1);
        }
    return u;
}

} // namespace calfem
