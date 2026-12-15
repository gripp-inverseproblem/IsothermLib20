//==============================================================================
// Name        : Frumkin.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Frumkin mathematical adsorption/sorption isotherm.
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
class Frumkin final {
public:
    Frumkin(Real p1, Real p2, Real p3) : qmax_(p1), k_(p2), g_(p3) {
        require_positive(qmax_, "q_max");
        require_positive(k_, "K");
        // g > 0 attractive, g < 0 repulsive, g = 0 Langmuir. The relation
        // ln(theta/(1-theta)) - g theta has slope 1/(theta(1-theta)) - g >= 4 - g,
        // so g < 4 gives one root with a finite derivative.
        require_finite(g_, "g");
        if (!(g_ < 4.0)) throw isotherm_error(error_code::outside_domain, "Frumkin requires g < 4 for a unique root");
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "independent variable");
        
        if (x == 0.0) return 0.0;
        const Real lx = std::log(k_) + std::log(x);
        Real lo = 0.0, hi = 1.0;
        // Bisect to full double resolution: a fixed iteration count cannot resolve
        // roots far below the initial bracket width (e.g. K*C = 1e-60).
        for (int i = 0; i < 2200; ++i) {
            const Real t = lo + (hi - lo) * 0.5;
            if (t == lo || t == hi) break;
            if (t == 0.0 || std::log(t) - std::log1p(-t) - g_ * t < lx) lo = t;
            else hi = t;
        }
        return qmax_ * (lo + (hi - lo) * 0.5);
    }

    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "independent variable for derivative");
        if (x == 0.0) return qmax_ * k_; // theta ~ K x as x -> 0

        const Real theta = evaluate(x) / qmax_;
        // Near saturation 1 - theta is recovered from the equilibrium relation,
        // because forming it by subtraction loses relative accuracy.
        const Real complement = theta < 0.5 ? 1.0 - theta
                                            : theta * std::exp(-g_ * theta) / (k_ * x);
        const Real direct = qmax_ * theta * complement
               / (x * (1.0 - g_ * theta * complement));
        if (numerics::all_normal(direct)) return direct;
        const Real log_complement = theta < 0.5
            ? std::log1p(-theta)
            : std::log(theta) - g_ * theta - std::log(k_) - std::log(x);
        return std::exp(std::log(qmax_) + std::log(theta) + log_complement - std::log(x) -
                        std::log1p(-g_ * theta * complement));
    }
    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 3> parameters() const noexcept {
        return {qmax_, k_, g_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] Frumkin with_parameters(const std::array<Real, 3>& p) const {
        return Frumkin{p[0], p[1], p[2]};
    }

private:
    Real qmax_;
    Real k_;
    Real g_;
    
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::Frumkin> {
    static constexpr std::size_t parameter_count = 3;
    static constexpr std::array<std::string_view, 3> parameter_names{"q_max", "K", "g"};
    static constexpr std::string_view identifier = "frumkin";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::implicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
