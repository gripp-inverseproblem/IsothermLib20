//==============================================================================
// Name        : HollKrich.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Legacy Holl–Krich branch; algebraically overlaps Langmuir–Freundlich.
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
/** @brief Legacy Holl–Krich branch; algebraically overlaps Langmuir–Freundlich. */
class HollKrich final {
public:
    HollKrich(Real p1, Real p2, Real p3) : a_(p1), b_(p2), c_(p3) {
        require_positive(a_, "HollKrich a");
        require_positive(b_, "HollKrich b");
        require_positive(c_, "HollKrich c");
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "equilibrium concentration");
        const Real q = a_, k = b_, n = c_;
        if (x == 0.0) return 0.0;
        const Real xn = std::pow(x, n);
        const Real kxn = k * xn;
        const Real direct = q * kxn / (1.0 + kxn);
        if (numerics::all_normal(xn, kxn, direct)) return direct;
        const Real z = std::log(k) + n * std::log(x);
        return std::exp(std::log(q) - numerics::softplus(-z));
    }
    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "concentration for the derivative");
        if (x == 0.0) return power_law_slope_at_zero(a_ * b_, c_, "HollKrich");
        const Real q = a_, k = b_, n = c_;
        const Real kxn = k * std::pow(x, n);
        const Real xm = std::pow(x, n - 1.0);
        const Real den = std::pow(1.0 + kxn, 2.0);
        const Real direct = q * k * n * xm / den;
        if (std::isfinite(kxn) && numerics::all_normal(xm, den, direct)) return direct;
        const Real log_x = std::log(x);
        const Real z = std::log(k) + n * log_x;
        return std::exp(std::log(q) + std::log(k) + std::log(n) + (n - 1.0) * log_x -
                        2.0 * numerics::softplus(z));
    }

    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 3> parameters() const noexcept {
        return {a_, b_, c_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] HollKrich with_parameters(const std::array<Real, 3>& p) const {
        return HollKrich{p[0], p[1], p[2]};
    }

private:
    Real a_, b_, c_;
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::HollKrich> {
    static constexpr std::size_t parameter_count = 3;
    static constexpr std::array<std::string_view, 3> parameter_names{"q_max", "K", "n"};
    static constexpr std::string_view identifier = "holl_krich";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
