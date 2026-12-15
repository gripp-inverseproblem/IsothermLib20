//==============================================================================
// Name        : Sips.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Legacy Sips expression; equivalent to Langmuir–Freundlich after exponent and affinity reparameterisation.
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
/** @brief Legacy Sips expression; equivalent to Langmuir–Freundlich after exponent and affinity reparameterisation. */
class Sips final {
public:
    Sips(Real p1, Real p2, Real p3) : a_(p1), b_(p2), c_(p3) {
        require_positive(a_, "Sips a");
        require_positive(b_, "Sips b");
        require_positive(c_, "Sips c");
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "equilibrium concentration");
        const Real q = a_, k = b_, n = c_;
        if (x == 0.0) return 0.0;
        const Real kx = k * x;
        const Real u = std::pow(kx, 1.0 / n);
        const Real direct = q * u / (1.0 + u);
        if (numerics::all_normal(kx, u, direct)) return direct;
        const Real z = (std::log(k) + std::log(x)) / n;
        return std::exp(std::log(q) - numerics::softplus(-z));
    }
    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "concentration for the derivative");
        if (x == 0.0) return power_law_slope_at_zero(a_ * std::pow(b_, 1.0 / c_), 1.0 / c_, "Sips");
        const Real q = a_, k = b_, n = c_;
        const Real kx = k * x;
        const Real u = std::pow(kx, 1.0 / n);
        const Real den = n * x * std::pow(1.0 + u, 2.0);
        const Real direct = q * u / den;
        if (numerics::all_normal(kx, u, den, direct)) return direct;
        const Real z = (std::log(k) + std::log(x)) / n;
        return std::exp(std::log(q) + z - std::log(n) - std::log(x) - 2.0 * numerics::softplus(z));
    }

    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 3> parameters() const noexcept {
        return {a_, b_, c_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] Sips with_parameters(const std::array<Real, 3>& p) const {
        return Sips{p[0], p[1], p[2]};
    }

private:
    Real a_, b_, c_;
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::Sips> {
    static constexpr std::size_t parameter_count = 3;
    static constexpr std::array<std::string_view, 3> parameter_names{"q_max", "K", "m"};
    static constexpr std::string_view identifier = "sips";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
