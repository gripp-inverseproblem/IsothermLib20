//==============================================================================
// Name        : origin.hpp
// Authors     : Joao Flavio Vasconcellos
// Version     : 2.1.0
// Description : Slope at zero of uptakes that behave as a power law near zero.
//
// Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
// Licence     : MIT License (see LICENSE.txt)
// SPDX-License-Identifier: MIT
//==============================================================================

#pragma once

//==============================================================================
// C++ standard library headers
//==============================================================================

#include <string>
#include <string_view>

//==============================================================================
// Isotherm++ headers
//==============================================================================

#include "isotherm/core/error.hpp"
#include "isotherm/core/type.hpp"

namespace isotherm {

/**
 * @brief Right derivative at x = 0 of an uptake q ~ c x^e as x -> 0+.
 *
 * Returns 0 for e > 1 and c for e = 1. For e < 1 the slope is unbounded and
 * an isotherm_error with error_code::outside_domain is thrown, so that a
 * real singularity is never replaced by a finite number.
 */
[[nodiscard]] inline Real power_law_slope_at_zero(Real coefficient, Real exponent,
                                                  std::string_view model) {
    if (exponent > Real{1}) return Real{0};
    if (exponent == Real{1}) return coefficient;
    throw isotherm_error(error_code::outside_domain,
                         std::string(model) + " derivative is unbounded at zero");
}

} // namespace isotherm
