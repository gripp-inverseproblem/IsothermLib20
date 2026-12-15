//==============================================================================
// Name        : Unilan.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : UNILAN uniform-energy-distribution model. The heterogeneity parameter a must be positive.
//
// Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
// Licence     : MIT License (see LICENSE.txt)
// SPDX-License-Identifier: MIT
//==============================================================================

#pragma once
//==============================================================================
// C++ standard library headers
//==============================================================================
#include <array>
#include <cmath>
#include <cstddef>
#include <string_view>
//==============================================================================
// Isotherm++ headers
//==============================================================================
#include "isotherm/core/traits.hpp"
#include "isotherm/core/numerics.hpp"
#include "isotherm/core/type.hpp"
#include "isotherm/core/validation.hpp"

namespace isotherm::models {
/** @brief UNILAN uniform-energy-distribution model. The heterogeneity parameter a must be positive. */
class Unilan final {
public:
    Unilan(Real p1, Real p2, Real p3) : a_(p1), b_(p2), c_(p3) {
        require_positive(a_, "Unilan a");
        require_positive(b_, "Unilan b");
        require_nonnegative(c_, "Unilan c"); // c = 0 is the Langmuir limit
        if (c_ > 50.0) {
            throw isotherm_error(error_code::outside_domain,
                                 "Heterogeneity spread above the safe exponential range");
        }
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "equilibrium concentration");
        const Real q = a_, k = b_, n = c_;
        if (x == 0.0) return 0.0;
        // ln[(1 + a e^s)/(1 + a e^-s)] = log1p(2 a sinh(s)/(1 + a e^-s)), a = k * x,
        // has no cancellation for small s; s = 0 is the Langmuir limit.
        // Below 1e-100 the heterogeneity correction is O(s^2), far under the unit
        // roundoff, and q/(2s) would overflow for subnormal s: use the Langmuir limit.
        if (n < 1e-100) return numerics::langmuir_term(q, k, x);
        const Real a = k * x;
        // For a > 1 divide by a, so that K C itself need not be representable.
        const Real ratio = a <= 1.0
            ? 2.0 * a * std::sinh(n) / (1.0 + a * std::exp(-n))
            : 2.0 * std::sinh(n) / (1.0 / a + std::exp(-n));
        return (q / (2.0 * n)) * std::log1p(ratio);
    }
    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "concentration for the derivative");
        const Real q = a_, k = b_, n = c_;
        const Real sinhc = n == 0.0 ? 1.0 : std::sinh(n) / n;
        // Difference of the two fractions written as one quotient to avoid
        // cancellation at high concentration.
        const Real den = (1.0 + k * x * std::exp(n)) * (1.0 + k * x * std::exp(-n));
        const Real direct = q * k * sinhc / den;
        if (numerics::all_normal(den, direct)) return direct;
        const Real z = std::log(k) + std::log(x);
        return std::exp(std::log(q) + std::log(k) + std::log(sinhc) - numerics::softplus(z + n) -
                        numerics::softplus(z - n));
    }

    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 3> parameters() const noexcept {
        return {a_, b_, c_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] Unilan with_parameters(const std::array<Real, 3>& p) const {
        return Unilan{p[0], p[1], p[2]};
    }

private:
    Real a_, b_, c_;
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::Unilan> {
    static constexpr std::size_t parameter_count = 3;
    static constexpr std::array<std::string_view, 3> parameter_names{"q_max", "K", "a"};
    static constexpr std::string_view identifier = "unilan";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
