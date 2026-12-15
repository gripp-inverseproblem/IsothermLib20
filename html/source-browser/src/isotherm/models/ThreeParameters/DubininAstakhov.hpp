//==============================================================================
// Name        : DubininAstakhov.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : DubininAstakhov mathematical adsorption/sorption isotherm.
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
class DubininAstakhov final {
public:
    DubininAstakhov(Real p1, Real p2, Real p3) : qmax_(p1), d_(p2), n_(p3) {
        require_positive(qmax_, "q_max");
        require_positive(d_, "D");
        require_positive(n_, "n");
        if (n_ < 1.0) throw isotherm_error(error_code::outside_domain, "n must be >= 1");
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "independent variable");
        if (x > 1.0) throw isotherm_error(error_code::outside_domain, "Relative pressure exceeds one");
        if (x == 0.0) return 0.0;
        const Real t = -std::log(x);
        const Real exponent = d_ * std::pow(t, n_);
        const Real factor = std::exp(-exponent);
        const Real direct = qmax_ * factor;
        if (numerics::all_normal(factor, direct) || factor == 1.0) return direct;
        return std::exp(std::log(qmax_) - exponent);
    }

    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "independent variable for derivative");
        if (x == 0.0) return 0.0; // q vanishes faster than any power of x
        if (x > 1.0) throw isotherm_error(error_code::outside_domain, "Relative pressure exceeds one");
        const Real t = -std::log(x);
        const Real q = evaluate(x);
        const Real tm = std::pow(t, n_ - 1.0);
        const Real direct = q * d_ * n_ * tm / x;
        if (std::isfinite(tm) && numerics::all_normal(q, direct)) return direct;
        if (t == 0.0) return direct; // x = 1: the slope is zero for n > 1
        // q can underflow, and 1/x overflow, while the slope is representable.
        const Real log_t = std::log(t);
        return std::exp(std::log(qmax_) - d_ * std::pow(t, n_) + std::log(d_) + std::log(n_) +
                        (n_ - 1.0) * log_t + t);
    }
    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 3> parameters() const noexcept {
        return {qmax_, d_, n_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] DubininAstakhov with_parameters(const std::array<Real, 3>& p) const {
        return DubininAstakhov{p[0], p[1], p[2]};
    }

private:
    Real qmax_;
    Real d_;
    Real n_;
    
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::DubininAstakhov> {
    static constexpr std::size_t parameter_count = 3;
    static constexpr std::array<std::string_view, 3> parameter_names{"q_max", "D", "n"};
    static constexpr std::string_view identifier = "dubinin_astakhov";
    static constexpr independent_variable variable = independent_variable::relative_pressure;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
