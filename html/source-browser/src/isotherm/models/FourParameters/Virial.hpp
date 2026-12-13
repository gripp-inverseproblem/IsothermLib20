//==============================================================================
// Name        : Virial.hpp
// Authors     : Joao Flavio Vasconcellos
// Version     : 2.1.0
// Description : Virial mathematical adsorption/sorption isotherm.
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
#include "isotherm/core/type.hpp"
#include "isotherm/core/validation.hpp"

namespace isotherm::models {
/**
 * @brief Virial isotherm x = (q/K_H) exp(A q + B q^2 + C q^3), solved for q.
 *
 * The coefficients may have either sign. The relation defines a unique,
 * increasing q(x) on x >= 0 if and only if
 * g(q) = 1 + A q + 2 B q^2 + 3 C q^3 > 0 for every q > 0, which the
 * constructor checks.
 */
class Virial final {
public:
    Virial(Real p1, Real p2, Real p3, Real p4) : kh_(p1), a_(p2), b_(p3), c_(p4) {
        require_positive(kh_, "K_H");
        require_finite(a_, "A");
        require_finite(b_, "B");
        require_finite(c_, "C");
        if (!monotone()) {
            throw isotherm_error(error_code::outside_domain,
                                 "Virial requires 1 + A q + 2B q^2 + 3C q^3 > 0 for all q > 0");
        }
    }

    [[nodiscard]] Real evaluate(Real x) const {
        require_nonnegative(x, "independent variable");
        
        if (x == 0.0) return 0.0;
        const Real lx = std::log(x) + std::log(kh_);
        const auto response = [&](Real q) { return std::log(q) + q * (a_ + q * (b_ + q * c_)); };
        Real lo = 0.0, hi = std::max(1.0, kh_ * x);
        // With negative coefficients the root can exceed K_H x: widen the bracket.
        while (response(hi) < lx) {
            lo = hi;
            hi *= 2.0;
            if (!std::isfinite(hi)) throw isotherm_error(error_code::no_convergence, "Virial bracket overflow");
        }
        // Bisect to full double resolution: a fixed iteration count cannot resolve
        // roots far below the initial bracket width (e.g. K*C = 1e-60).
        for (int i = 0; i < 2200; ++i) {
            const Real q = lo + (hi - lo) * 0.5;
            if (q == lo || q == hi) break;
            if (response(q) < lx) lo = q;
            else hi = q;
        }
        return lo + (hi - lo) * 0.5;
    }

    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "independent variable for derivative");
        if (x == 0.0) return kh_; // q ~ K_H x as x -> 0
        const Real q = evaluate(x);
        return q / (x * slope_factor(q));
    }
    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 4> parameters() const noexcept {
        return {kh_, a_, b_, c_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] Virial with_parameters(const std::array<Real, 4>& p) const {
        return Virial{p[0], p[1], p[2], p[3]};
    }

private:
    [[nodiscard]] Real slope_factor(Real q) const {
        return 1.0 + q * (a_ + q * (2.0 * b_ + q * 3.0 * c_));
    }
    // g(0) = 1, so g > 0 on (0, inf) holds if the leading behaviour is
    // non-negative and g is positive at every positive stationary point.
    [[nodiscard]] bool monotone() const {
        if (c_ < 0.0) return false;
        if (c_ == 0.0 && b_ < 0.0) return false;
        if (c_ == 0.0 && b_ == 0.0) return a_ >= 0.0;
        // g'(q) = A + 4B q + 9C q^2
        Real roots[2];
        int count = 0;
        if (c_ == 0.0) {
            roots[count++] = -a_ / (4.0 * b_);
        } else {
            const Real disc = 16.0 * b_ * b_ - 36.0 * a_ * c_;
            if (disc >= 0.0) {
                const Real s = std::sqrt(disc);
                roots[count++] = (-4.0 * b_ - s) / (18.0 * c_);
                roots[count++] = (-4.0 * b_ + s) / (18.0 * c_);
            }
        }
        for (int i = 0; i < count; ++i) {
            if (roots[i] > 0.0 && !(slope_factor(roots[i]) > 0.0)) return false;
        }
        return true;
    }
    Real kh_;
    Real a_;
    Real b_;
    Real c_;
    
};
} // namespace isotherm::models

namespace isotherm {
template<> struct model_traits<models::Virial> {
    static constexpr std::size_t parameter_count = 4;
    static constexpr std::array<std::string_view, 4> parameter_names{"K_H", "A", "B", "C"};
    static constexpr std::string_view identifier = "virial";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::implicit_equation;
    static constexpr bool temperature_dependent = false;
};
} // namespace isotherm
