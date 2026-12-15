//==============================================================================
// Name        : FloryHugginsVST.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : FloryHugginsVST mathematical adsorption/sorption isotherm.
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
#include "isotherm/core/validation.hpp"

namespace isotherm::models {
class FloryHugginsVST final {
public:
    FloryHugginsVST(Real p1, Real p2, Real p3) : qmax_(p1), kh_(p2), alpha_(p3) {
        require_positive(qmax_, "q_max");
        require_positive(kh_, "K_H");
        // alpha is the ratio of adsorbate to vacancy size minus one, so alpha > -1;
        // alpha = 0 gives Langmuir. d ln x / d theta > 0 for every alpha > -1.
        require_finite(alpha_, "alpha");
        if (!(alpha_ > -1.0)) {
            throw isotherm_error(error_code::outside_domain, "FloryHugginsVST requires alpha > -1");
        }
        
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "independent variable");
        
        if (x == 0.0) return 0.0;
        const Real lx = std::log(x) + std::log(kh_) - std::log(qmax_);
        Real lo = 0.0, hi = 1.0;
        // Bisect to full double resolution: a fixed iteration count cannot resolve
        // roots far below the initial bracket width (e.g. K*C = 1e-60).
        for (int i = 0; i < 2200; ++i) {
            const Real t = lo + (hi - lo) * 0.5;
            if (t == lo || t == hi) break;
            const Real lhs = std::log(t) - std::log1p(-t)
                     + alpha_ * alpha_ * t / (1.0 + alpha_ * t);
            if (lhs < lx) lo = t; else hi = t;
        }
        return qmax_ * (lo + (hi - lo) * 0.5);
    }

    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "independent variable for derivative");
        if (x == 0.0) return kh_; // q ~ K_H x as x -> 0
        const Real theta = evaluate(x) / qmax_;
        // Near saturation 1 - theta is recovered from the equilibrium relation,
        // because forming it by subtraction loses relative accuracy.
        const Real complement = theta < 0.5 ? 1.0 - theta
            : qmax_ * theta * std::exp(alpha_ * alpha_ * theta / (1.0 + alpha_ * theta)) / (kh_ * x);
        const Real d = 1.0 / (theta * complement) +
                         alpha_ * alpha_ / std::pow(1.0 + alpha_ * theta, 2.0);
        const Real direct = qmax_ / (x * d);
        if (numerics::all_normal(direct)) return direct;
        // Multiply d by 1 - theta, which keeps it bounded near saturation.
        const Real log_complement = theta < 0.5
            ? std::log1p(-theta)
            : std::log(qmax_) + std::log(theta) + alpha_ * alpha_ * theta / (1.0 + alpha_ * theta) -
              std::log(kh_) - std::log(x);
        const Real scaled = 1.0 / theta + complement * alpha_ * alpha_ / std::pow(1.0 + alpha_ * theta, 2.0);
        return std::exp(std::log(qmax_) + log_complement - std::log(x) - std::log(scaled));
    }
    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 3> parameters() const noexcept {
        return {qmax_, kh_, alpha_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] FloryHugginsVST with_parameters(const std::array<Real, 3>& p) const {
        return FloryHugginsVST{p[0], p[1], p[2]};
    }

private:
    Real qmax_;
    Real kh_;
    Real alpha_;
    
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::FloryHugginsVST> {
    static constexpr std::size_t parameter_count = 3;
    static constexpr std::array<std::string_view, 3> parameter_names{"q_max", "K_H", "alpha"};
    static constexpr std::string_view identifier = "flory_huggins_v_s_t";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::implicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
