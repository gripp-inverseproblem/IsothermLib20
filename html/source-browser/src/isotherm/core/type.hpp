//==============================================================================
// Name        : type.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Central floating-point type for Isotherm++ numerical values.
//
// Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
// Licence     : MIT License (see LICENSE.txt)
// SPDX-License-Identifier: MIT
//==============================================================================

#pragma once

// Parameter and result validation relies on std::isfinite and std::isnan,
// which -ffast-math and -ffinite-math-only allow the compiler to remove.
#if defined(__FAST_MATH__) || defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__
#error "Isotherm++ must not be compiled with -ffast-math or -ffinite-math-only: they disable its validation of non-finite values."
#endif

namespace isotherm {

using Real = double;

} // namespace isotherm
