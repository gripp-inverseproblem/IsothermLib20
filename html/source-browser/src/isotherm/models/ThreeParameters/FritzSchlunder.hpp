//==============================================================================
// Name        : FritzSchlunder.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Three-parameter legacy Fritz–Schlunder formula, algebraically linked to Redlich–Peterson.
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
/** @brief Three-parameter legacy Fritz–Schlunder formula, algebraically linked to Redlich–Peterson. */
class FritzSchlunder final {
public:
    FritzSchlunder(Real p1, Real p2, Real p3) : a_(p1), b_(p2), c_(p3) {
        require_positive(a_, "FritzSchlunder a");
        require_positive(b_, "FritzSchlunder b");
        require_positive(c_, "FritzSchlunder c");
        // dq/dC is proportional to 1 - c z/(1 + z), z = a C^c, which tends to
        // 1 - c: the uptake decreases at large concentration when c > 1.
        if (c_ > 1.0) {
            throw isotherm_error(error_code::outside_domain,
                                 "FritzSchlunder requires exponent c <= 1 for an increasing isotherm");
        }
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "equilibrium concentration");
        const Real q = a_, k = b_, n = c_;
        if (x == 0.0) return 0.0;
        const Real xn = std::pow(x, n);
        const Real direct = q * k * x / (1.0 + q * xn);
        if (numerics::all_normal(xn, direct) && std::isfinite(q * xn)) return direct;
        const Real w = std::log(q) + n * std::log(x);
        return std::exp(std::log(q) + std::log(k) + std::log(x) - numerics::softplus(w));
    }
    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "concentration for the derivative");
        if (x == 0.0) return a_ * b_;
        const Real q = a_, k = b_, n = c_;
        const Real qxn = q * std::pow(x, n);
        const Real direct = (q * k / (1.0 + qxn)) * (1.0 - n * qxn / (1.0 + qxn));
        if (std::isfinite(qxn) && numerics::all_normal(direct)) return direct;
        const Real w = std::log(q) + n * std::log(x);
        const Real factor = numerics::affine_logistic(1.0, n, w);
        return numerics::signed_exp(factor, std::log(q) + std::log(k) + std::log(std::fabs(factor)) -
                                          numerics::softplus(w));
    }

    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 3> parameters() const noexcept {
        return {a_, b_, c_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] FritzSchlunder with_parameters(const std::array<Real, 3>& p) const {
        return FritzSchlunder{p[0], p[1], p[2]};
    }

private:
    Real a_, b_, c_;
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::FritzSchlunder> {
    static constexpr std::size_t parameter_count = 3;
    static constexpr std::array<std::string_view, 3> parameter_names{"Q", "K", "m"};
    static constexpr std::string_view identifier = "fritz_schlunder";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
