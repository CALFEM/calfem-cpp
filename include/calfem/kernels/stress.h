//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

// Allocation-free stress kernels (see calfem/kernels/config.h).

#pragma once

#include <calfem/kernels/config.h>

#include <cmath>

namespace calfem::kernels {

// Von Mises effective stress of a 3D stress state s = [xx, yy, zz, xy, xz, yz] (the order of
// hooke with ptype 4 and soli8s), as effmises(es, 4).
CALFEM_HOST_DEVICE inline double von_mises(const double s[6])
{
    double sx = s[0], sy = s[1], sz = s[2];
    double txy = s[3], txz = s[4], tyz = s[5];
    return std::sqrt(sx * sx + sy * sy + sz * sz - sx * sy - sy * sz - sz * sx +
                     3.0 * (txy * txy + txz * txz + tyz * tyz));
}

} // namespace calfem::kernels
