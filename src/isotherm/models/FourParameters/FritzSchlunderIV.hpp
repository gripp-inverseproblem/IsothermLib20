//==============================================================================
// Name        : FritzSchlunderIV.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Legacy four-parameter Fritz–Schlunder response.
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
/** @brief Legacy four-parameter Fritz–Schlunder response. */
class FritzSchlunderIV final {
public:
    FritzSchlunderIV(Real p1, Real p2, Real p3, Real p4) : qmax_(p1), k1_(p2), k2_(p3), k3_(p4) {
        require_positive(qmax_, "FritzSchlunderIV q_max");
        require_positive(k1_, "FritzSchlunderIV K1");
        require_positive(k2_, "FritzSchlunderIV K2");
        require_positive(k3_, "FritzSchlunderIV K3");
        // dq/dC = (q/C)(K2 - K3 z/(1 + z)) tends to (q/C)(K2 - K3): the uptake
        // decreases at large concentration unless K3 <= K2.
        if (k3_ > k2_) {
            throw isotherm_error(error_code::outside_domain,
                                 "FritzSchlunderIV requires K3 <= K2 for an increasing isotherm");
        }
        if (k3_ > 1.0) {
            throw isotherm_error(error_code::outside_domain,
                                 "FritzSchlunderIV requires K3 <= 1");
        }
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "equilibrium concentration");
        if (x == 0.0) return 0.0;
        const Real z = k1_ * std::pow(x, k3_);
        const Real xk = std::pow(x, k2_);
        const Real direct = qmax_ * xk / (1.0 + z);
        if (std::isfinite(z) && numerics::all_normal(xk, direct)) return direct;
        const Real log_x = std::log(x);
        return std::exp(std::log(qmax_) + k2_ * log_x - numerics::softplus(std::log(k1_) + k3_ * log_x));
    }

    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "concentration for the derivative");
        if (x == 0.0) return power_law_slope_at_zero(qmax_, k2_, "FritzSchlunderIV");
        const Real z = k1_ * std::pow(x, k3_);
        const Real q = evaluate(x);
        const Real direct = q / x * (k2_ - k3_ * z / (1.0 + z));
        if (std::isfinite(z) && numerics::all_normal(q, direct)) return direct;
        const Real log_x = std::log(x);
        const Real w = std::log(k1_) + k3_ * log_x;
        const Real factor = numerics::affine_logistic(k2_, k3_, w);
        return numerics::signed_exp(factor, std::log(qmax_) + (k2_ - 1.0) * log_x - numerics::softplus(w) +
                                          std::log(std::fabs(factor)));
    }

    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 4> parameters() const noexcept {
        return {qmax_, k1_, k2_, k3_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] FritzSchlunderIV with_parameters(const std::array<Real, 4>& p) const {
        return FritzSchlunderIV{p[0], p[1], p[2], p[3]};
    }

private:
    Real qmax_, k1_, k2_, k3_;
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::FritzSchlunderIV> {
    static constexpr std::size_t parameter_count = 4;
    static constexpr std::array<std::string_view, 4> parameter_names{"q_max", "K1", "K2", "K3"};
    static constexpr std::string_view identifier = "fritz_schlunder_i_v";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
