//==============================================================================
// Name        : Quadratic.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Quadratic mathematical adsorption/sorption isotherm.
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
class Quadratic final {
public:
    Quadratic(Real p1, Real p2, Real p3) : qmax_(p1), ka_(p2), kb_(p3) {
        require_positive(qmax_, "q_max");
        require_positive(ka_, "K_a");
        require_positive(kb_, "K_b");
        
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "independent variable");
        
        if (x == 0.0) return 0.0;
        const Real d = 1.0 + ka_ * x + kb_ * x * x;
        const Real direct = qmax_ * x * (ka_ + 2.0 * kb_ * x) / d;
        if (std::isfinite(d) && numerics::all_normal(direct)) return direct;
        // Divide numerator and denominator by x^2, y = 1/x, so that x^2 is not formed.
        const Real y = 1.0 / x;
        return qmax_ * (ka_ * y + 2.0 * kb_) / ((y + ka_) * y + kb_);
    }

    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "independent variable for derivative");
        if (x == 0.0) return qmax_ * ka_;
        
        // Simplified numerator: the x^3 and x terms of N'D - ND' cancel
        // exactly, so they are not formed in floating point.
        const Real d = 1.0 + ka_ * x + kb_ * x * x;
        const Real direct = qmax_ * (ka_ + 4.0 * kb_ * x + ka_ * kb_ * x * x) / (d * d);
        if (std::isfinite(d * d) && numerics::all_normal(direct)) return direct;
        // Same quotient divided by x^4, y = 1/x; the factor y^2 is applied last.
        const Real y = 1.0 / x;
        const Real dy = (y + ka_) * y + kb_;
        return (qmax_ * ((ka_ * y + 4.0 * kb_) * y + ka_ * kb_) / (dy * dy)) * y * y;
    }
    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 3> parameters() const noexcept {
        return {qmax_, ka_, kb_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] Quadratic with_parameters(const std::array<Real, 3>& p) const {
        return Quadratic{p[0], p[1], p[2]};
    }

private:
    Real qmax_;
    Real ka_;
    Real kb_;
    
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::Quadratic> {
    static constexpr std::size_t parameter_count = 3;
    static constexpr std::array<std::string_view, 3> parameter_names{"q_max", "K_a", "K_b"};
    static constexpr std::string_view identifier = "quadratic";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
