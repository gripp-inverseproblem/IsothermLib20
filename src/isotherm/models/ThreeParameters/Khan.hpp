//==============================================================================
// Name        : Khan.hpp
// Authors     : Joao Flavio Vasconcellos
// Version     : 2.1.0
// Description : Power-denominator Khan form; large concentrations may exhibit a turnover for n > 1.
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
#include "isotherm/core/type.hpp"
#include "isotherm/core/validation.hpp"

namespace isotherm::models {
/** @brief Power-denominator Khan form; large concentrations may exhibit a turnover for n > 1. */
class Khan final {
public:
    Khan(Real p1, Real p2, Real p3) : a_(p1), b_(p2), c_(p3) {
        require_positive(a_, "Khan a");
        require_positive(b_, "Khan b");
        require_positive(c_, "Khan c");
        // The derivative contains the factor 1 + (1 - c) K C, which becomes
        // negative at large concentration when c > 1: the uptake would then decrease.
        if (c_ > 1.0) {
            throw isotherm_error(error_code::outside_domain,
                                 "Khan requires exponent c <= 1 for an increasing isotherm");
        }
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "equilibrium concentration");
        const Real q = a_, k = b_, n = c_;
        if (x == 0.0) return 0.0;
        return q * (k * x) / std::pow(1.0 + k * x, n);
    }
    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "concentration for the derivative");
        if (x == 0.0) return a_ * b_;
        const Real q = a_, k = b_, n = c_;
        return q * k * (1.0 + (1.0 - n) * k * x) / std::pow(1.0 + k * x, n + 1.0);
    }

    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 3> parameters() const noexcept {
        return {a_, b_, c_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] Khan with_parameters(const std::array<Real, 3>& p) const {
        return Khan{p[0], p[1], p[2]};
    }

private:
    Real a_, b_, c_;
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::Khan> {
    static constexpr std::size_t parameter_count = 3;
    static constexpr std::array<std::string_view, 3> parameter_names{"q_max", "K", "n"};
    static constexpr std::string_view identifier = "khan";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
