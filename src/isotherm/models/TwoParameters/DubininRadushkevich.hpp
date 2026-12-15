//==============================================================================
// Name        : DubininRadushkevich.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Classical Dubinin–Radushkevich equation in relative pressure.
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

#include "isotherm/core/gas_constant.hpp"
#include "isotherm/core/numerics.hpp"
#include "isotherm/core/traits.hpp"
#include "isotherm/core/type.hpp"
#include "isotherm/core/validation.hpp"

namespace isotherm::models {

/**
 * @brief Classical Dubinin–Radushkevich pore-filling equation.
 *
 * q = q_s exp(-beta epsilon^2),  epsilon = RT ln(1/x),  0 <= x <= 1,
 *
 * with x = p/p_s the relative pressure and temperature an independent input in
 * kelvin. q(1) = q_s. The liquid-phase variant with epsilon = RT ln(1 + 1/C)
 * is provided separately as DubininRadushkevichLiquid. With n = 2 and
 * D = beta (RT)^2, DubininAstakhov reproduces this equation.
 */
class DubininRadushkevich final {
public:
    explicit DubininRadushkevich(
        Real capacity, Real energy_coefficient,
        gas_constant_unit energy_unit = gas_constant_unit::joule_per_mole_kelvin)
        : energy_unit_(energy_unit), gas_constant_(molar_gas_constant(energy_unit)),
          capacity_(capacity), energy_coefficient_(energy_coefficient) {
        require_positive(capacity_, "DubininRadushkevich capacity");
        require_positive(energy_coefficient_, "DubininRadushkevich energy coefficient");
    }

    /** @brief Uptake at relative pressure x, 0 <= x <= 1. */
    [[nodiscard]] Real evaluate(Real relative_pressure, Real temperature) const {
        require_nonnegative(relative_pressure, "relative pressure");
        require_positive(temperature, "temperature in kelvin");
        if (relative_pressure == 0.0) return 0.0;
        const Real epsilon = gas_constant_ * temperature * minus_log(relative_pressure);
        const Real exponent = energy_coefficient_ * epsilon * epsilon;
        const Real factor = std::exp(-exponent);
        const Real direct = capacity_ * factor;
        if (numerics::all_normal(factor, direct)) return direct;
        // The exponential can underflow before it is multiplied by q_s.
        return std::exp(std::log(capacity_) - exponent);
    }

    /** @brief dq/dx = 2 beta epsilon RT q / x; zero at x = 0 and at x = 1. */
    [[nodiscard]] Real derivative(Real relative_pressure, Real temperature) const {
        require_nonnegative(relative_pressure, "relative pressure");
        require_positive(temperature, "temperature in kelvin");
        if (relative_pressure == 0.0) return 0.0;
        const Real log_term = minus_log(relative_pressure);
        if (log_term == 0.0) return 0.0;
        // Work with ln q rather than q: the slope can be a normal number
        // where q itself underflows, for example near x = 1e-20.
        const Real rt = gas_constant_ * temperature;
        const Real epsilon = rt * log_term;
        const Real log_value = std::log(capacity_) - energy_coefficient_ * epsilon * epsilon;
        const Real log_slope = std::log(2.0) + std::log(energy_coefficient_) +
            2.0 * std::log(rt) + std::log(log_term) - std::log(relative_pressure);
        return std::exp(log_value + log_slope);
    }

    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 2> parameters() const noexcept {
        return {capacity_, energy_coefficient_};
    }

    /** @brief Copy with new parameters; the constructor validates them. The energy unit is kept. */
    [[nodiscard]] DubininRadushkevich with_parameters(const std::array<Real, 2>& p) const {
        return DubininRadushkevich{p[0], p[1], energy_unit_};
    }

private:
    [[nodiscard]] static Real minus_log(Real relative_pressure) {
        if (relative_pressure > 1.0) {
            throw isotherm_error(error_code::outside_domain,
                                 "DubininRadushkevich requires relative pressure not above 1");
        }
        return -std::log(relative_pressure);
    }
    gas_constant_unit energy_unit_;
    Real gas_constant_;
    Real capacity_;
    Real energy_coefficient_;
};

} // namespace isotherm::models

namespace isotherm {

/** @brief Compile-time traits for the classical Dubinin–Radushkevich equation. */
template<> struct model_traits<models::DubininRadushkevich> {
    static constexpr std::size_t parameter_count = 2;
    static constexpr std::array<std::string_view, 2> parameter_names{"q_s", "beta"};
    static constexpr std::string_view identifier = "dubinin_radushkevich";
    static constexpr independent_variable variable = independent_variable::relative_pressure;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = true;
};

} // namespace isotherm
