//==============================================================================
// Name        : Virial.hpp
// Authors     : Joao Flavio Vasconcellos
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
#include <limits>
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
        // Bracket the root in t = ln q, so that neither K_H x nor q itself has
        // to be representable while the bracket is built, then bisect on q.
        const Real lx = std::log(x) + std::log(kh_);
        const Real t_max = std::log(std::numeric_limits<Real>::max());
        const Real t_min = std::log(std::numeric_limits<Real>::denorm_min());
        Real t_hi = std::clamp(lx, t_min, t_max);
        Real t_lo = t_hi;
        Real step = 1.0;
        if (response(std::exp(t_hi)) < lx) {
            for (;;) {
                t_lo = t_hi;
                t_hi = std::min(t_hi + step, t_max);
                step *= 2.0;
                if (!(response(std::exp(t_hi)) < lx)) break;
                if (t_hi == t_max) return std::numeric_limits<Real>::infinity(); // q above the double range
            }
        } else {
            for (;;) {
                t_hi = t_lo;
                t_lo = std::max(t_lo - step, t_min);
                step *= 2.0;
                if (response(std::exp(t_lo)) < lx) break;
                if (t_lo == t_min) return 0.0; // q below the smallest subnormal
            }
        }
        // Bisect on q to full double resolution.
        Real lo = std::exp(t_lo), hi = std::exp(t_hi);
        for (int i = 0; i < 2200; ++i) {
            const Real q = lo + (hi - lo) * 0.5;
            if (q == lo || q == hi) break;
            if (response(q) < lx) lo = q;
            else hi = q;
        }
        return lo + (hi - lo) * 0.5;
    }

    /** @brief dq/dx = K_H exp(-P(q)) / g(q), with P(q) = A q + B q^2 + C q^3. */
    [[nodiscard]] Real derivative(Real x) const {
        require_nonnegative(x, "independent variable for derivative");
        if (x == 0.0) return kh_; // q ~ K_H x as x -> 0
        const Real q = evaluate(x);
        if (!std::isfinite(q)) return q;
        // Written without q/x: q can underflow while the slope stays representable.
        const Real p = polynomial(q);
        const Real damping = std::exp(-p);
        if (std::isnormal(damping)) {
            const Real slope = kh_ * damping;
            if (std::isnormal(slope)) return slope / slope_factor(q);
        }
        return std::exp(std::log(kh_) - p) / slope_factor(q);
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
    [[nodiscard]] Real polynomial(Real q) const {
        return q * (a_ + q * (b_ + q * c_));
    }
    /** ln x(q) - ln K_H, increasing in q when the constructor accepts the coefficients. */
    [[nodiscard]] Real response(Real q) const {
        if (q == 0.0) return -std::numeric_limits<Real>::infinity();
        return std::log(q) + polynomial(q);
    }
    [[nodiscard]] Real slope_factor(Real q) const {
        return 1.0 + q * (a_ + q * (2.0 * b_ + q * 3.0 * c_));
    }
    // g(0) = 1, so g > 0 on (0, inf) holds if the leading behaviour is
    // non-negative and g is positive at every positive stationary point.
    // The stationary points solve 9C q^2 + 4B q + A = 0. The coefficients are
    // scaled by their largest magnitude, so the discriminant cannot overflow,
    // and the root affected by cancellation is taken from Vieta's relation.
    [[nodiscard]] bool monotone() const {
        if (c_ < 0.0) return false;
        if (c_ == 0.0 && b_ < 0.0) return false;
        if (c_ == 0.0 && b_ == 0.0) return a_ >= 0.0;
        Real roots[2];
        int count = 0;
        if (c_ == 0.0) {
            roots[count++] = -a_ / (4.0 * b_);
        } else {
            const Real scale = std::max({std::fabs(a_), 4.0 * std::fabs(b_), 9.0 * c_});
            const Real qa = 9.0 * c_ / scale, qb = 4.0 * b_ / scale, qc = a_ / scale;
            const Real disc = qb * qb - 4.0 * qa * qc;
            if (disc >= 0.0) {
                const Real s = std::sqrt(disc);
                const Real t = -0.5 * (qb + std::copysign(s, qb));
                if (t != 0.0) {
                    roots[count++] = t / qa;
                    roots[count++] = qc / t;
                } else {
                    roots[count++] = 0.0; // qb = 0 and qc = 0: double root at zero
                }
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
