//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

// Configuration for the low-level element kernels in calfem/kernels/.
//
// The kernels are header-only, work on plain arrays, never allocate, log or throw, so that the
// same code can be called from serial loops, OpenMP threads and (compiled with nvcc or hipcc)
// GPU device code.

#pragma once

#if defined(__CUDACC__) || defined(__HIPCC__)
#define CALFEM_HOST_DEVICE __host__ __device__
#else
#define CALFEM_HOST_DEVICE
#endif
