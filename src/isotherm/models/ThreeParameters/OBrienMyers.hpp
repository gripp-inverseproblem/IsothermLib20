//==============================================================================
// Name        : OBrienMyers.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : OBrienMyers mathematical adsorption/sorption isotherm.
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
class OBrienMyers final {
public:
    OBrienMyers(Real p1, Real p2, Real p3) : qmax_(p1), b_(p2), sigma_(p3) {
        require_positive(qmax_, "q_max");
        require_positive(b_, "b");
        require_nonnegative(sigma_, "sigma"); // sigma = 0 gives Langmuir
        if (sigma_ >= 1.0) throw isotherm_error(error_code::outside_domain, "OBrienMyers requires sigma < 1");
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "independent variable");
        
        if (x == 0.0) return 0.0;
        const Real z = b_ * x;
        const Real cube = std::pow(1.0 + z, 3.0);
        const Real direct = qmax_ * (z / (1.0 + z) + sigma_ * sigma_ *
               z * (1.0 - z) / (2.0 * cube));
        if (numerics::all_normal(z, cube, direct)) return direct;
        // With f = z/(1+z) and g = 1/(1+z): q = q_max f (1 + sigma^2 (g - f) g/2).
        const Real lz = std::log(b_) + std::log(x);
        const Real f = numerics::logistic(lz), g = numerics::logistic(-lz);
        return std::exp(std::log(qmax_) - numerics::softplus(-lz) +
                        std::log1p(0.5 * sigma_ * sigma_ * (g - f) * g));
    }

    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "independent variable for derivative");
        
        const Real z = b_ * x;
        const Real quartic = std::pow(1.0 + z, 4.0);
        const Real direct = qmax_ * b_ * (1.0 / std::pow(1.0 + z, 2.0) +
               sigma_ * sigma_ * (1.0 - 4.0*z + z*z) /
               (2.0 * quartic));
        if (std::isfinite(z * z) && numerics::all_normal(quartic, direct)) return direct;
        // q_max b g^2 (1 + sigma^2 (g^2 - 4 f g + f^2)/2), f = z/(1+z), g = 1/(1+z).
        const Real lz = std::log(b_) + std::log(x);
        const Real f = numerics::logistic(lz), g = numerics::logistic(-lz);
        return std::exp(std::log(qmax_) + std::log(b_) - 2.0 * numerics::softplus(lz) +
                        std::log1p(0.5 * sigma_ * sigma_ * (g * g - 4.0 * f * g + f * f)));
    }
    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 3> parameters() const noexcept {
        return {qmax_, b_, sigma_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] OBrienMyers with_parameters(const std::array<Real, 3>& p) const {
        return OBrienMyers{p[0], p[1], p[2]};
    }

private:
    Real qmax_;
    Real b_;
    Real sigma_;
    
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::OBrienMyers> {
    static constexpr std::size_t parameter_count = 3;
    static constexpr std::array<std::string_view, 3> parameter_names{"q_max", "b", "sigma"};
    static constexpr std::string_view identifier = "o_brien_myers";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
