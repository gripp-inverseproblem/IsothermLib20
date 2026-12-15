//==============================================================================
// Name        : MarczewskiJaroniec.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Legacy Marczewski–Jaroniec heterogeneous-surface equation.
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
/** @brief Legacy Marczewski–Jaroniec heterogeneous-surface equation. */
class MarczewskiJaroniec final {
public:
    MarczewskiJaroniec(Real p1, Real p2, Real p3, Real p4) : qmax_(p1), k1_(p2), k2_(p3), k3_(p4) {
        require_positive(qmax_, "MarczewskiJaroniec q_max");
        require_positive(k1_, "MarczewskiJaroniec K1");
        require_positive(k2_, "MarczewskiJaroniec K2");
        require_positive(k3_, "MarczewskiJaroniec K3");
        // Heterogeneity exponents of the generalised Langmuir form: 0 < n, m <= 1
        // (K2 = n, K3 = m). m = 1 gives Toth, m = n = 1 gives Langmuir.
        if (k2_ > 1.0 || k3_ > 1.0) {
            throw isotherm_error(error_code::outside_domain,
                                 "MarczewskiJaroniec requires 0 < K2, K3 <= 1");
        }
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "equilibrium concentration");
        if (x == 0.0) return 0.0;
        const Real z = std::pow(k1_ * x, k2_);
        const Real direct = qmax_ * std::pow(z / (1.0 + z), k3_ / k2_);
        if (std::isfinite(z) && numerics::all_normal(k1_ * x, z, direct)) return direct;
        const Real w = k2_ * (std::log(k1_) + std::log(x));
        return std::exp(std::log(qmax_) - (k3_ / k2_) * numerics::softplus(-w));
    }

    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "concentration for the derivative");
        if (x == 0.0) {
            // q ~ q_max (K1 C)^K3 near zero.
            if (k3_ == 1.0) return qmax_ * k1_;
            throw isotherm_error(error_code::outside_domain,
                                 "MarczewskiJaroniec derivative is unbounded at zero when K3 < 1");
        }
        const Real z = std::pow(k1_ * x, k2_);
        const Real q = evaluate(x);
        const Real direct = q * k3_ / (x * (1.0 + z));
        if (std::isfinite(z) && numerics::all_normal(q, direct)) return direct;
        const Real w = k2_ * (std::log(k1_) + std::log(x));
        return std::exp(std::log(qmax_) - (k3_ / k2_) * numerics::softplus(-w) + std::log(k3_) -
                        std::log(x) - numerics::softplus(w));
    }

    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 4> parameters() const noexcept {
        return {qmax_, k1_, k2_, k3_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] MarczewskiJaroniec with_parameters(const std::array<Real, 4>& p) const {
        return MarczewskiJaroniec{p[0], p[1], p[2], p[3]};
    }

private:
    Real qmax_, k1_, k2_, k3_;
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::MarczewskiJaroniec> {
    static constexpr std::size_t parameter_count = 4;
    static constexpr std::array<std::string_view, 4> parameter_names{"q_max", "K1", "K2", "K3"};
    static constexpr std::string_view identifier = "marczewski_jaroniec";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
