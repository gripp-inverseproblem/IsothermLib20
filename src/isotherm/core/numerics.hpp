//==============================================================================
// Name        : numerics.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Scale-safe helpers shared by the isotherm implementations.
//
// Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
// Licence     : MIT License (see LICENSE.txt)
// SPDX-License-Identifier: MIT
//==============================================================================

#pragma once
//==============================================================================
// C++ standard library headers
//==============================================================================
#include <algorithm>
#include <cmath>
//==============================================================================
// Isotherm++ headers
//==============================================================================
#include "isotherm/core/type.hpp"

/**
 * @file numerics.hpp
 * @brief Numerical policy for results whose intermediates leave the double range.
 *
 * Each model first evaluates its formula as written, which is the most
 * accurate route for ordinary arguments. The result is accepted when it and
 * the intermediates that can overflow or underflow are normal numbers.
 * Otherwise the model falls back to an equivalent expression built from
 * logarithms, which stays representable whenever the exact result is. The
 * fallback loses about |ln y| units in the last place, so it is used only
 * where the direct formula has already failed.
 */
namespace isotherm::numerics {

/** @brief True when every argument is a normal (finite, non-zero, non-subnormal) number. */
template<class... Values>
[[nodiscard]] inline bool all_normal(Values... values) noexcept {
    return (std::isnormal(values) && ...);
}

/** @brief ln(1 + e^z) without overflow for large z or cancellation for small z. */
[[nodiscard]] inline Real softplus(Real z) noexcept {
    return z > Real{0} ? z + std::log1p(std::exp(-z)) : std::log1p(std::exp(z));
}

/** @brief e^z / (1 + e^z), evaluated on the side where the exponential cannot overflow. */
[[nodiscard]] inline Real logistic(Real z) noexcept {
    if (z >= Real{0}) return Real{1} / (Real{1} + std::exp(-z));
    const Real e = std::exp(z);
    return e / (Real{1} + e);
}

/** @brief ln(e^a + e^b). */
[[nodiscard]] inline Real log_add_exp(Real a, Real b) noexcept {
    const Real hi = std::max(a, b);
    const Real lo = std::min(a, b);
    return hi + std::log1p(std::exp(lo - hi));
}

/** @brief a - b u/(1 + u) with u = e^z, written to avoid cancellation when u is large. */
[[nodiscard]] inline Real affine_logistic(Real a, Real b, Real z) noexcept {
    if (z <= Real{0}) return a - b * logistic(z);
    return (a - b) + b * logistic(-z);
}

/** @brief Langmuir fraction q k x/(1 + k x) for k, x > 0, safe at any scale. */
[[nodiscard]] inline Real langmuir_term(Real q, Real k, Real x) noexcept {
    if (x == Real{0}) return Real{0};
    const Real kx = k * x;
    if (std::isinf(kx)) return q;
    const Real direct = q * (kx / (Real{1} + kx));
    if (all_normal(kx, direct)) return direct;
    const Real z = std::log(k) + std::log(x);
    return std::exp(std::log(q) - softplus(-z));
}

/** @brief Langmuir slope q k/(1 + k x)^2 for k > 0, x >= 0, safe at any scale. */
[[nodiscard]] inline Real langmuir_slope(Real q, Real k, Real x) noexcept {
    const Real kx = k * x;
    if (std::isfinite(kx)) {
        const Real inv = Real{1} / (Real{1} + kx);
        const Real direct = (q * inv) * (k * inv);
        if (all_normal(inv, direct)) return direct;
    }
    const Real z = std::log(k) + std::log(x);
    return std::exp(std::log(q) + std::log(k) - Real{2} * softplus(z));
}

/** @brief sign(s) exp(log_magnitude): reassembles a signed result from its logarithm. */
[[nodiscard]] inline Real signed_exp(Real sign, Real log_magnitude) noexcept {
    return std::copysign(std::exp(log_magnitude), sign);
}

} // namespace isotherm::numerics
