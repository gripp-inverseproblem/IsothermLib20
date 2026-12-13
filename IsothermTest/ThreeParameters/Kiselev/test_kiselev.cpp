//==============================================================================
// Name        : test_kiselev.cpp
// Authors     : Joao Flavio Vasconcellos
// Version     : 2.1.0
// Description : Independent reference, derivative and domain tests for Kiselev.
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
using isotherm::models::Kiselev;
TEST(KiselevModel, TraitsAndConcept) {
    static_assert(isotherm::model_traits<Kiselev>::parameter_count == 3);
    static_assert(isotherm::scalar_isotherm<Kiselev>);
    static_assert(isotherm::differentiable_scalar_isotherm<Kiselev>);
    static_assert(isotherm::model_traits<Kiselev>::temperature_dependent == false);
}
TEST(KiselevModel, IndependentReferenceValues) {
    const Kiselev model{5, 0.8, 0.6};
    EXPECT_NEAR(isotherm::evaluate(model, 0.8), 2.240755142422779, 1e-10 * (1.0 + std::abs(2.240755142422779)));
    EXPECT_NEAR(isotherm::evaluate(model, 2.0), 3.4691074951083034, 1e-10 * (1.0 + std::abs(3.4691074951083034)));
    EXPECT_DOUBLE_EQ(isotherm::evaluate(model, 0.0), 0.0);
}
TEST(KiselevModel, DerivativeMatchesCentralDifference) {
    const Kiselev model{5, 0.8, 0.6};
    const isotherm::Real h = 1e-5;
    const isotherm::Real numerical = (isotherm::evaluate(model, 1.3 + h) -
                              isotherm::evaluate(model, 1.3 - h)) / (2.0 * h);
    const isotherm::Real analytical = isotherm::derivative(model, 1.3);
    EXPECT_NEAR(analytical, numerical, 2e-6 * (1.0 + std::abs(analytical)));
}
TEST(KiselevModel, RejectsInvalidParametersAndInputs) {
    EXPECT_THROW((Kiselev{0.0, 0.8, 0.6}), isotherm::isotherm_error);
    EXPECT_THROW((Kiselev{5, -1.0, 0.6}), isotherm::isotherm_error);
    const Kiselev model{5, 0.8, 0.6};
    EXPECT_THROW(static_cast<void>(isotherm::evaluate(model, -0.1)), isotherm::isotherm_error);
    EXPECT_THROW(static_cast<void>(isotherm::evaluate(model, std::numeric_limits<isotherm::Real>::infinity())), isotherm::isotherm_error);
    // The derivative at zero is the Henry slope, the limit of q/x.
    EXPECT_NEAR(isotherm::derivative(model, 0.0), 4.0, 1e-14 * (4.0));
    EXPECT_NEAR((isotherm::evaluate(model, 1e-9)) / 1e-9, 4.0, 1e-7 * (4.0));
    
}
TEST(KiselevModel, SpanEvaluation) {
    const Kiselev model{5, 0.8, 0.6};
    std::array<isotherm::Real,3> input{0.3,0.8,2.0}, output{-1.0,-1.0,-1.0};
    isotherm::evaluate_into(model, std::span<const isotherm::Real>(input), std::span<isotherm::Real>(output));
    EXPECT_NEAR(output[1], 2.240755142422779, 1e-10);
}
} // namespace
