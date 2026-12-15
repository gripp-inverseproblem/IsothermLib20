//==============================================================================
// Name        : Baudu.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Legacy Baudu expression with a positive low-concentration limit.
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
#include "isotherm/core/origin.hpp"
#include "isotherm/core/validation.hpp"

namespace isotherm::models {
/** @brief Legacy Baudu expression with a positive low-concentration limit. */
class Baudu final {
public:
    Baudu(Real p1, Real p2, Real p3, Real p4) : qmax_(p1), k1_(p2), k2_(p3), k3_(p4) {
        require_positive(qmax_, "Baudu q_max");
        require_positive(k1_, "Baudu K1");
        require_positive(k2_, "Baudu K2");
        require_positive(k3_, "Baudu K3");
        if (!(k3_ < 1.0 && k2_ < 1.0 + k3_)) {
            throw isotherm_error(error_code::outside_domain,
                                 "Baudu requires K3 < 1 and K2 < 1 + K3");
        }
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "equilibrium concentration");
        if (x == 0.0) return 0.0;
        const Real p = 1.0 - k2_ + k3_;
        const Real z = k1_ * std::pow(x, 1.0 - k2_);
        const Real xp = std::pow(x, p);
        const Real direct = qmax_ * k1_ * xp / (1.0 + z);
        if (std::isfinite(z) && numerics::all_normal(xp, direct)) return direct;
        const Real log_x = std::log(x);
        const Real w = std::log(k1_) + (1.0 - k2_) * log_x;
        return std::exp(std::log(qmax_) + std::log(k1_) + p * log_x - numerics::softplus(w));
    }

    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "concentration for the derivative");
        if (x == 0.0) return baudu_slope_at_zero();
        const Real z = k1_ * std::pow(x, 1.0 - k2_);
        const Real q = evaluate(x);
        const Real direct = q / x * (k3_ + (1.0 - k2_) / (1.0 + z));
        if (std::isfinite(z) && numerics::all_normal(q, direct)) return direct;
        const Real log_x = std::log(x);
        const Real w = std::log(k1_) + (1.0 - k2_) * log_x;
        const Real factor = k3_ + (1.0 - k2_) * numerics::logistic(-w);
        return numerics::signed_exp(factor, std::log(qmax_) + std::log(k1_) + (k3_ - k2_) * log_x -
                                          numerics::softplus(w) + std::log(std::fabs(factor)));
    }

    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 4> parameters() const noexcept {
        return {qmax_, k1_, k2_, k3_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] Baudu with_parameters(const std::array<Real, 4>& p) const {
        return Baudu{p[0], p[1], p[2], p[3]};
    }

private:
    // q = q_max K1 C^(1-K2+K3)/(1 + K1 C^(1-K2)). Near zero the denominator
    // tends to 1 when 1 - K2 > 0, so q ~ q_max K1 C^(1-K2+K3); otherwise
    // q ~ q_max C^K3 (times K1/(1+K1) when K2 = 1), with K3 < 1.
    [[nodiscard]] Real baudu_slope_at_zero() const {
        if (1.0 - k2_ > 0.0) return power_law_slope_at_zero(qmax_ * k1_, 1.0 - k2_ + k3_, "Baudu");
        return power_law_slope_at_zero(qmax_, k3_, "Baudu");
    }
    Real qmax_, k1_, k2_, k3_;
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::Baudu> {
    static constexpr std::size_t parameter_count = 4;
    static constexpr std::array<std::string_view, 4> parameter_names{"q_max", "K1", "K2", "K3"};
    static constexpr std::string_view identifier = "baudu";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
