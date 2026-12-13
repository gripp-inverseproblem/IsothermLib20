//==============================================================================
// Name        : test_halsey.cpp
// Authors     : Joao Flavio Vasconcellos
// Version     : 2.1.0
// Description : Independent numerical and domain tests of Halsey.
//
// Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
// Licence     : MIT License (see LICENSE.txt)
// SPDX-License-Identifier: MIT
//==============================================================================

//==============================================================================
// C++ standard library headers
//==============================================================================
#include <cmath>
#include <limits>
//==============================================================================
// Isotherm++ headers
//==============================================================================
#include "isotherm/isotherm.hpp"
//==============================================================================
// GoogleTest headers
//==============================================================================
#include <gtest/gtest.h>

using isotherm::Real;

namespace {
using Model = isotherm::models::Halsey;

/** @brief Verify compile-time metadata and the model's parameter count. */
TEST(HalseyModel, ModelTraits) {
    static_assert(isotherm::model_traits<Model>::parameter_count == 2);
    static_assert(isotherm::differentiable_scalar_isotherm<Model>);
    EXPECT_EQ(isotherm::model_traits<Model>::parameter_names.size(), 2U);
    EXPECT_EQ(isotherm::model_traits<Model>::temperature_dependent, false);
}

/** @brief Independently verify a finite positive example and its derivative. */
TEST(HalseyModel, DerivativeFiniteDifference) {
    const Model model{3.0, 2.3};
    const Real x = 0.4;
    constexpr Real h = 1e-6;
    const Real value = isotherm::evaluate(model, x);
    const Real slope = isotherm::derivative(model, x);
    const Real fd = (isotherm::evaluate(model, x+h) -
        isotherm::evaluate(model, x-h))/(2*h);
    EXPECT_TRUE(std::isfinite(value));
    EXPECT_TRUE(std::isfinite(slope));
    EXPECT_NEAR(slope, fd, 1e-6 * (1 + std::abs(slope)));
}

/** @brief Reject invalid finite and nonfinite parameters at construction. */
TEST(HalseyModel, ParameterValidation) {
    EXPECT_THROW(static_cast<void>(Model{0.0, 2.3}), isotherm::isotherm_error);
    EXPECT_THROW(static_cast<void>(Model{3.0, 0.0}), isotherm::isotherm_error);
    EXPECT_THROW(static_cast<void>(Model{-1.0, 2.3}), isotherm::isotherm_error);
    EXPECT_THROW(static_cast<void>(Model{3.0, std::numeric_limits<Real>::infinity()}), isotherm::isotherm_error);
}

/** @brief Relative pressure must lie in [0, 1); the derivative needs x > 0. */
TEST(HalseyModel, InputValidation) {
    const Model model{3.0, 2.3};
    EXPECT_THROW(static_cast<void>(isotherm::evaluate(model, -1.0)), isotherm::isotherm_error);
    EXPECT_THROW(static_cast<void>(isotherm::evaluate(model, 1.0)), isotherm::isotherm_error);
    EXPECT_THROW(static_cast<void>(isotherm::evaluate(model, 2.0)), isotherm::isotherm_error);
    EXPECT_THROW(static_cast<void>(isotherm::evaluate(model, std::numeric_limits<Real>::quiet_NaN())), isotherm::isotherm_error);
    EXPECT_THROW(static_cast<void>(isotherm::derivative(model, 0.0)), isotherm::isotherm_error);
    EXPECT_DOUBLE_EQ(isotherm::evaluate(model, 0.0), 0.0);
}

/** @brief Check the defining equation q^n (-ln x) = A with independent arithmetic. */
TEST(HalseyModel, IndependentIdentity) {
    const Model model{3.0, 2.3};
    for (const Real x : {1e-8, 0.1, 0.5, 0.9, 0.999}) {
        const Real q = isotherm::evaluate(model, x);
        EXPECT_NEAR(std::pow(q, 2.3) * (-std::log(x)), 3.0, 1e-12 * 3.0);
    }
}

/** @brief The original Halsey isotherm increases from zero and diverges at saturation. */
TEST(HalseyModel, MonotoneWithLimits) {
    const Model model{3.0, 2.3};
    Real previous = 0.0;
    for (int i = 1; i < 1000; ++i) {
        const Real x = i / 1000.0;
        const Real q = isotherm::evaluate(model, x);
        EXPECT_GT(q, previous);
        EXPECT_GT(isotherm::derivative(model, x), 0.0);
        previous = q;
    }
    EXPECT_LT(isotherm::evaluate(model, 1e-300), 0.2);
    EXPECT_GT(isotherm::evaluate(model, 1.0 - 1e-15), 1e6);
}

/** @brief Halsey(A, n) equals FrenkelHalseyHill(A^(1/n), 1, n). */
TEST(HalseyModel, SpecialCaseOfFrenkelHalseyHill) {
    const Model model{3.0, 2.3};
    const isotherm::models::FrenkelHalseyHill fhh{std::pow(3.0, 1.0 / 2.3), 1.0, 2.3};
    for (const Real x : {1e-10, 1e-3, 0.2, 0.7, 0.99}) {
        EXPECT_NEAR(isotherm::evaluate(model, x), isotherm::evaluate(fhh, x),
                    1e-14 * isotherm::evaluate(fhh, x));
        EXPECT_NEAR(isotherm::derivative(model, x), isotherm::derivative(fhh, x),
                    1e-13 * isotherm::derivative(fhh, x));
    }
}
}
