//==============================================================================
// Name        : DubininRadushkevichLiquid.hpp
// Authors     : Joao Flavio Vasconcellos
// Version     : 2.1.0
// Description : Liquid-phase Dubinin–Radushkevich variant with potential RT ln(1 + 1/C).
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

#include "isotherm/core/gas_constant.hpp"
#include "isotherm/core/traits.hpp"
#include "isotherm/core/type.hpp"
#include "isotherm/core/validation.hpp"

namespace isotherm::models {

/** @brief Liquid-phase variant of Dubinin–Radushkevich used for solutes, with potential epsilon = RT ln(1 + 1/C) and C a dimensionless concentration. It is not the classical gas-phase equation, whose potential is RT ln(p_s/p); see DubininRadushkevich. */
class DubininRadushkevichLiquid final {
public:
    explicit DubininRadushkevichLiquid(
        Real capacity, Real energy_coefficient,
        gas_constant_unit energy_unit = gas_constant_unit::joule_per_mole_kelvin)
        : energy_unit_(energy_unit), gas_constant_(molar_gas_constant(energy_unit)),
          capacity_(capacity), energy_coefficient_(energy_coefficient) {
        require_positive(capacity_, "DubininRadushkevichLiquid capacity");
        require_positive(energy_coefficient_, "DubininRadushkevichLiquid energy coefficient");
    }

    /** @brief Evaluate the model on its documented mathematical domain. */
    [[nodiscard]] Real evaluate(Real concentration, Real temperature) const {
        require_nonnegative(concentration, "dimensionless equilibrium concentration");
        require_positive(temperature, "temperature in kelvin");
        if (concentration == 0.0) return 0.0;
        const Real epsilon = gas_constant_ * temperature * polanyi_log(concentration);
        return capacity_ * std::exp(-energy_coefficient_ * epsilon * epsilon);
    }

    /** @brief Analytical derivative with respect to concentration. */
    [[nodiscard]] Real derivative(Real concentration, Real temperature) const {
        require_nonnegative(concentration, "dimensionless equilibrium concentration");
        require_positive(temperature, "temperature in kelvin");
        if (concentration == 0.0) return 0.0;
        const Real epsilon = gas_constant_ * temperature * polanyi_log(concentration);
        // Work with ln q rather than q: the slope can be a normal number
        // where q itself underflows.
        const Real log_value = std::log(capacity_) - energy_coefficient_ * epsilon * epsilon;
        const Real log_slope = std::log(2.0) + std::log(energy_coefficient_) +
            std::log(epsilon) + std::log(gas_constant_) + std::log(temperature) -
            std::log(concentration) - std::log1p(concentration);
        return std::exp(log_value + log_slope);
    }

    /** @brief Parameters in the order of model_traits::parameter_names. */
    [[nodiscard]] std::array<Real, 2> parameters() const noexcept {
        return {capacity_, energy_coefficient_};
    }

    /** @brief Copy with new parameters; the constructor validates them. The energy unit is kept. */
    [[nodiscard]] DubininRadushkevichLiquid with_parameters(const std::array<Real, 2>& p) const {
        return DubininRadushkevichLiquid{p[0], p[1], energy_unit_};
    }

private:
    /** @brief log(1 + 1/C) without reciprocal overflow at small C and
     *  without cancellation at large C. */
    [[nodiscard]] static Real polanyi_log(Real concentration) {
        return concentration < 1.0 ? std::log1p(concentration) - std::log(concentration)
                                   : std::log1p(1.0 / concentration);
    }
    gas_constant_unit energy_unit_;
    Real gas_constant_;
    Real capacity_;
    Real energy_coefficient_;
};

} // namespace isotherm::models

namespace isotherm {

/** @brief Compile-time traits for the liquid-phase Dubinin–Radushkevich variant. */
template<> struct model_traits<models::DubininRadushkevichLiquid> {
    static constexpr std::size_t parameter_count = 2;
    static constexpr std::array<std::string_view, 2> parameter_names{"q_s", "beta"};
    static constexpr std::string_view identifier = "dubinin_radushkevich_liquid";
    static constexpr independent_variable variable = independent_variable::concentration;
    static constexpr equation_type equation = equation_type::explicit_equation;
    static constexpr bool temperature_dependent = true;
};

} // namespace isotherm
