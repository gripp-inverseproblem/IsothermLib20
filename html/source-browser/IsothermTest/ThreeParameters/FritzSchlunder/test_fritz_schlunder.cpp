//==============================================================================
// Name        : test_fritz_schlunder.cpp
// Authors     : Joao Flavio Vasconcellos
// Version     : 2.1.0
// Description : Independent reference, derivative and domain tests for FritzSchlunder.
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
#include <limits>
#include <span>
//==============================================================================
// Isotherm++ headers
//==============================================================================
#include "isotherm/isotherm.hpp"
//==============================================================================
// GoogleTest headers
//==============================================================================
#include <gtest/gtest.h>

namespace {
using isotherm::models::FritzSchlunder;
TEST(FritzSchlunderModel, TraitsAndConcept) {
    static_assert(isotherm::model_traits<FritzSchlunder>::parameter_count == 3);
    static_assert(isotherm::scalar_isotherm<FritzSchlunder>);
    static_assert(isotherm::differentiable_scalar_isotherm<FritzSchlunder>);
    static_assert(isotherm::model_traits<FritzSchlunder>::temperature_dependent == false);
}
TEST(FritzSchlunderModel, IndependentReferenceValues) {
    const FritzSchlunder model{0.9, 0.65, 0.85};
    EXPECT_NEAR(isotherm::evaluate(model, 0.8), 0.26827057848659185, 1e-10 * (1.0 + std::abs(0.26827057848659185)));
    EXPECT_NEAR(isotherm::evaluate(model, 2.0), 0.44618157249111647, 1e-10 * (1.0 + std::abs(0.44618157249111647)));
    EXPECT_DOUBLE_EQ(isotherm::evaluate(model, 0.0), 0.0);
}
TEST(FritzSchlunderModel, DerivativeMatchesCentralDifference) {
    const FritzSchlunder model{0.9, 0.65, 0.85};
    const isotherm::Real h = 1e-5;
    const isotherm::Real numerical = (isotherm::evaluate(model, 1.3 + h) -
                              isotherm::evaluate(model, 1.3 - h)) / (2.0 * h);
    const isotherm::Real analytical = isotherm::derivative(model, 1.3);
    EXPECT_NEAR(analytical, numerical, 2e-6 * (1.0 + std::abs(analytical)));
}
TEST(FritzSchlunderModel, RejectsInvalidParametersAndInputs) {
    EXPECT_THROW((FritzSchlunder{0.0, 0.65, 0.85}), isotherm::isotherm_error);
    EXPECT_THROW((FritzSchlunder{0.9, -1.0, 0.85}), isotherm::isotherm_error);
    const FritzSchlunder model{0.9, 0.65, 0.85};
    EXPECT_THROW(static_cast<void>(isotherm::evaluate(model, -0.1)), isotherm::isotherm_error);
    EXPECT_THROW(static_cast<void>(isotherm::evaluate(model, std::numeric_limits<isotherm::Real>::infinity())), isotherm::isotherm_error);
    // At zero the derivative is the finite limit of q(x)/x.
    EXPECT_NEAR(isotherm::derivative(model, 0.0), isotherm::evaluate(model, 1e-30) / 1e-30,
                1e-6 * (1.0 + std::abs(isotherm::derivative(model, 0.0))));
    
}
TEST(FritzSchlunderModel, SpanEvaluation) {
    const FritzSchlunder model{0.9, 0.65, 0.85};
    std::array<isotherm::Real,3> input{0.3,0.8,2.0}, output{-1.0,-1.0,-1.0};
    isotherm::evaluate_into(model, std::span<const isotherm::Real>(input), std::span<isotherm::Real>(output));
    EXPECT_NEAR(output[1], 0.26827057848659185, 1e-10);
}
} // namespace
