//==============================================================================
// Name        : RadkePrausnitsIII.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Legacy Radke–Prausnitz III form with a concentration power in the denominator.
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
/** @brief Legacy Radke–Prausnitz III form with a concentration power in the denominator. */
class RadkePrausnitsIII final {
public:
    RadkePrausnitsIII(Real p1, Real p2, Real p3) : a_(p1), b_(p2), c_(p3) {
        require_positive(a_, "RadkePrausnitsIII a");
        require_positive(b_, "RadkePrausnitsIII b");
        // Tran et al. (2023): 0 <= n <= 1. n = 0 gives a Langmuir isotherm and
        // n = 1 a linear one; for n > 1 the Henry and Freundlich limits at low
        // and high concentration would be interchanged.
        require_nonnegative(c_, "RadkePrausnitsIII exponent n");
        if (c_ > 1.0) {
            throw isotherm_error(error_code::outside_domain,
                                 "RadkePrausnitsIII requires 0 <= n <= 1");
        }
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "equilibrium concentration");
        const Real q = a_, k = b_, n = c_;
        if (x == 0.0) return 0.0;
        // Equivalent to A K C^n/(1 + K C^(n-1)) without the negative power of C,
        // which overflows at small C when n < 1.
        const Real s = std::pow(x, 1.0 - n);
        const Real direct = q * k * x / (k + s);
        if (std::isfinite(s) && numerics::all_normal(direct)) return direct;
        // A x/(1 + e^v), v = (1 - n) ln C - ln K.
        const Real v = (1.0 - n) * std::log(x) - std::log(k);
        return std::exp(std::log(q) + std::log(x) - numerics::softplus(v));
    }
    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "concentration for the derivative");
        const Real q = a_, k = b_, n = c_;
        // dq/dC = A K (K + n C^(1-n))/(K + C^(1-n))^2, which at C = 0 gives A
        // for n < 1 and A K/(1 + K) for n = 1.
        const Real s = std::pow(x, 1.0 - n);
        const Real d = k + s;
        const Real direct = q * k * (k + n * s) / (d * d);
        if (std::isfinite(s) && numerics::all_normal(d * d, direct)) return direct;
        // A (n u + 1)/(1 + u)^2 with u = e^v = C^(1-n)/K, written as positive terms.
        const Real v = (1.0 - n) * std::log(x) - std::log(k);
        const Real log_tail = (n == 0.0)
            ? -numerics::softplus(v)
            : std::log(n * numerics::logistic(v) + numerics::logistic(-v));
        return std::exp(std::log(q) - numerics::softplus(v) + log_tail);
    }

    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 3> parameters() const noexcept {
        return {a_, b_, c_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] RadkePrausnitsIII with_parameters(const std::array<Real, 3>& p) const {
        return RadkePrausnitsIII{p[0], p[1], p[2]};
    }

private:
    Real a_, b_, c_;
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::RadkePrausnitsIII> {
    static constexpr std::size_t parameter_count = 3;
    static constexpr std::array<std::string_view, 3> parameter_names{"A", "K", "n"};
    static constexpr std::string_view identifier = "radke_prausnits_i_i_i";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
