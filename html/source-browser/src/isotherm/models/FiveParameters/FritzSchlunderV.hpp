//==============================================================================
// Name        : FritzSchlunderV.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : FritzSchlunderV mathematical adsorption/sorption isotherm.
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
class FritzSchlunderV final {
public:
    FritzSchlunderV(Real p1, Real p2, Real p3, Real p4, Real p5) : qmax_(p1), k1_(p2), k2_(p3), k3_(p4), k4_(p5) {
        require_positive(qmax_, "q_max");
        require_positive(k1_, "K1");
        require_positive(k2_, "K2");
        require_positive(k3_, "K3");
        require_positive(k4_, "K4");
        // dq/dC = (q/C)(K3 - K4 v/(K1 + v)) tends to (q/C)(K3 - K4): the uptake
        // decreases at large concentration unless K4 <= K3. Only the ratios
        // q_max/K1 and K2/K1 affect q, so the five parameters are not all
        // independent in a fit.
        if (k4_ > k3_) {
            throw isotherm_error(error_code::outside_domain,
                                 "FritzSchlunderV requires K4 <= K3 for an increasing isotherm");
        }
        
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "independent variable");
        
        if (x == 0.0) return 0.0;
        const Real v = k2_ * std::pow(x, k4_);
        const Real xk = std::pow(x, k3_);
        const Real direct = qmax_ * xk / (k1_ + v);
        if (std::isfinite(v) && numerics::all_normal(xk, direct)) return direct;
        const Real log_x = std::log(x);
        const Real w = std::log(k2_) - std::log(k1_) + k4_ * log_x;
        return std::exp(std::log(qmax_) - std::log(k1_) + k3_ * log_x - numerics::softplus(w));
    }

    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "independent variable for derivative");
        if (x == 0.0) return power_law_slope_at_zero(qmax_ / k1_, k3_, "FritzSchlunderV");
        
        const Real v = k2_ * std::pow(x, k4_);
        const Real q = evaluate(x);
        const Real direct = q / x * (k3_ - k4_ * v / (k1_ + v));
        if (std::isfinite(v) && numerics::all_normal(q, direct)) return direct;
        const Real log_x = std::log(x);
        const Real w = std::log(k2_) - std::log(k1_) + k4_ * log_x;
        const Real factor = numerics::affine_logistic(k3_, k4_, w);
        return numerics::signed_exp(factor, std::log(qmax_) - std::log(k1_) + (k3_ - 1.0) * log_x -
                                          numerics::softplus(w) + std::log(std::fabs(factor)));
    }
    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 5> parameters() const noexcept {
        return {qmax_, k1_, k2_, k3_, k4_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] FritzSchlunderV with_parameters(const std::array<Real, 5>& p) const {
        return FritzSchlunderV{p[0], p[1], p[2], p[3], p[4]};
    }

private:
    Real qmax_;
    Real k1_;
    Real k2_;
    Real k3_;
    Real k4_;
    
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::FritzSchlunderV> {
    static constexpr std::size_t parameter_count = 5;
    static constexpr std::array<std::string_view, 5> parameter_names{"q_max", "K1", "K2", "K3", "K4"};
    static constexpr std::string_view identifier = "fritz_schlunder_v";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
