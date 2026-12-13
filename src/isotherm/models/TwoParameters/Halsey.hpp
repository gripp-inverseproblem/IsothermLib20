//==============================================================================
// Name        : Halsey.hpp
// Authors     : Joao Flavio Vasconcellos
// Version     : 2.1.0
// Description : Two-parameter Halsey multilayer isotherm in relative pressure.
//
// Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
// Licence     : MIT License (see LICENSE.txt)
// SPDX-License-Identifier: MIT
//==============================================================================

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
#include "isotherm/core/type.hpp"
#include "isotherm/core/validation.hpp"

namespace isotherm::models {

/**
 * @brief Halsey multilayer isotherm in relative pressure.
 *
 * q = [A / (-ln x)]^(1/n),  0 <= x < 1,  with x = p/p_s.
 *
 * This is the original gas-adsorption form. It increases from zero at x = 0
 * and diverges as x approaches 1. It equals FrenkelHalseyHill with C_s = 1,
 * q_m = A^(1/n) and s = n. The reciprocal-concentration power law
 * q = (K/C)^(1/n) sometimes attributed to Halsey decreases with C and is not
 * provided.
 */
class Halsey final {
public:
    explicit Halsey(Real coefficient, Real exponent) : coefficient_(coefficient), exponent_(exponent) {
        require_positive(coefficient_, "Halsey coefficient A");
        require_positive(exponent_, "Halsey exponent n");
    }

    /** @brief Uptake at relative pressure x, 0 <= x < 1. */
    [[nodiscard]] Real evaluate(Real relative_pressure) const {
        require_nonnegative(relative_pressure, "relative pressure");
        if (relative_pressure == 0.0) return 0.0;
        const Real log_term = minus_log(relative_pressure);
        const Real result = std::exp((std::log(coefficient_) - std::log(log_term)) / exponent_);
        require_finite(result, "Halsey uptake");
        return result;
    }

    /** @brief dq/dx = q / (n x (-ln x)); unbounded at x = 0. */
    [[nodiscard]] Real derivative(Real relative_pressure) const {
        require_positive(relative_pressure, "relative pressure for the derivative");
        const Real log_term = minus_log(relative_pressure);
        const Real result = (evaluate(relative_pressure) / exponent_) / relative_pressure / log_term;
        require_finite(result, "Halsey derivative");
        return result;
    }

    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 2> parameters() const noexcept {
        return {coefficient_, exponent_};
    }

    /** @brief Copy with new parameters; the constructor validates them. */
    [[nodiscard]] Halsey with_parameters(const std::array<Real, 2>& p) const {
        return Halsey{p[0], p[1]};
    }

private:
    [[nodiscard]] static Real minus_log(Real x) {
        if (!(x < 1.0)) {
            throw isotherm_error(error_code::outside_domain,
                                 "Halsey requires relative pressure below 1");
        }
        return -std::log(x);
    }
    Real coefficient_;
    Real exponent_;
};

} // namespace isotherm::models

namespace isotherm {

/** @brief Compile-time traits for the Halsey isotherm. */
template<> struct model_traits<models::Halsey> {
    static constexpr std::size_t parameter_count = 2;
    static constexpr std::array<std::string_view, 2> parameter_names{"A", "n"};
    static constexpr std::string_view identifier = "halsey";
    static constexpr independent_variable variable = independent_variable::relative_pressure;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = false;
};

} // namespace isotherm
