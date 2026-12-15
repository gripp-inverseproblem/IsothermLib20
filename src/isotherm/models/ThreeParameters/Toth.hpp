//==============================================================================
// Name        : Toth.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Toth heterogeneous-surface model in the legacy parameter convention.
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
/** @brief Toth heterogeneous-surface model in the legacy parameter convention. */
class Toth final {
public:
    Toth(Real p1, Real p2, Real p3) : a_(p1), b_(p2), c_(p3) {
        require_positive(a_, "Toth a");
        require_positive(b_, "Toth b");
        require_positive(c_, "Toth c");
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "equilibrium concentration");
        const Real q = a_, k = b_, n = c_;
        if (x == 0.0) return 0.0;
        const Real xn = std::pow(x, n);
        const Real direct = q * x / std::pow(1.0 / k + xn, 1.0 / n);
        if (std::isfinite(xn) && numerics::all_normal(direct)) return direct;
        // q x/(1/K + x^n)^(1/n) = q (1 + e^(-z))^(-1/n), z = ln K + n ln x.
        const Real z = std::log(k) + n * std::log(x);
        return std::exp(std::log(q) - numerics::softplus(-z) / n);
    }
    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "concentration for the derivative");
        if (x == 0.0) return a_ * std::pow(b_, 1.0 / c_);
        const Real q = a_, k = b_, n = c_;
        const Real xn = std::pow(x, n);
        const Real direct = q / k / std::pow(1.0 / k + xn, 1.0 + 1.0 / n);
        if (std::isfinite(xn) && numerics::all_normal(direct)) return direct;
        const Real log_k = std::log(k);
        const Real log_sum = numerics::log_add_exp(-log_k, n * std::log(x)); // ln(1/K + x^n)
        return std::exp(std::log(q) - log_k - (1.0 + 1.0 / n) * log_sum);
    }

    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 3> parameters() const noexcept {
        return {a_, b_, c_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] Toth with_parameters(const std::array<Real, 3>& p) const {
        return Toth{p[0], p[1], p[2]};
    }

private:
    Real a_, b_, c_;
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::Toth> {
    static constexpr std::size_t parameter_count = 3;
    static constexpr std::array<std::string_view, 3> parameter_names{"q_max", "K", "n"};
    static constexpr std::string_view identifier = "toth";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
