//==============================================================================
// Name        : test_model_properties.cpp
// Authors     : Joao Flavio Vasconcellos
// Version     : 2.1.0
// Description : Monotonicity, sign and identity tests that do not depend on references.
//
// Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
// Licence     : MIT License (see LICENSE.txt)
// SPDX-License-Identifier: MIT
//==============================================================================

//==============================================================================
// C++ standard library headers
//==============================================================================

#include <algorithm>
#include <cmath>
#include <set>
#include <string>
#include <string_view>

//==============================================================================
// Isotherm++ and local headers
//==============================================================================

#include "isotherm/isotherm.hpp"
#include "../ReferenceValues/reference_values.hpp"

//==============================================================================
// GoogleTest headers
//==============================================================================

#include <gtest/gtest.h>

namespace {

using isotherm::Real;
using isotherm_reference::Case;
namespace m = isotherm::models;

// Henderson and Smith are functions of temperature at fixed water activity,
// and sorption decreases with temperature; they are not isotherms in x.
const std::set<std::string_view> kFunctionsOfTemperature{"Henderson", "Smith"};

class ModelProperties : public ::testing::TestWithParam<Case> {};

// Properties of every catalogued parameter set, evaluated on a dense grid
// rather than at reference points: these checks do not depend on any
// transcription of the equations, so they also guard against errors that a
// reference computed from the same specification would reproduce.
TEST_P(ModelProperties, UptakeIsFiniteNonNegativeAndIncreasing) {
    const Case& c = GetParam();
    if (kFunctionsOfTemperature.contains(c.name)) GTEST_SKIP() << "function of temperature";
    // The catalogued reference points lie inside the admissible domain, so no
    // point of a grid between the first and the last of them may be rejected.
    const Real lower = c.points.front().x, upper = c.points.back().x;
    const Real span = std::log10(upper / lower);
    Real previous = 0.0;
    for (int k = 0; k <= 4000; ++k) {
        const Real x = std::min(upper, lower * std::pow(10.0, span * k / 4000.0));
        Real q = 0.0, d = 0.0;
        try {
            q = c.q(x, c.temperature);
            d = c.dqdx(x, c.temperature);
        } catch (const isotherm::isotherm_error& e) {
            FAIL() << c.name << " rejected x = " << x << " inside the domain: " << e.what();
        }
        ASSERT_TRUE(std::isfinite(q)) << c.name << " at x = " << x;
        ASSERT_GE(q, 0.0) << c.name << " at x = " << x;
        ASSERT_GE(d, 0.0) << c.name << " has a negative slope at x = " << x;
        ASSERT_GE(q, previous * (1.0 - 1e-12)) << c.name << " decreases at x = " << x;
        previous = q;
    }
}

// The derivative at zero is either the limit of q(x)/x, when it is finite,
// or rejected, in which case q(x)/x must grow as x decreases.
TEST_P(ModelProperties, DerivativeAtZeroIsTheLimitOrRejected) {
    const Case& c = GetParam();
    if (kFunctionsOfTemperature.contains(c.name)) GTEST_SKIP() << "function of temperature";
    constexpr Real h = 1e-30, h_far = 1e-10;
    Real ratio = 0.0, ratio_far = 0.0;
    try {
        ratio = c.q(h, c.temperature) / h;
        ratio_far = c.q(h_far, c.temperature) / h_far;
    } catch (const isotherm::isotherm_error&) {
        GTEST_SKIP() << "zero is outside the domain";
    }
    bool finite = true;
    Real slope = 0.0;
    try {
        slope = c.dqdx(0.0, c.temperature);
    } catch (const isotherm::isotherm_error&) {
        finite = false;
    }
    if (finite) {
        ASSERT_TRUE(std::isfinite(slope)) << c.name;
        if (slope == 0.0) EXPECT_LT(ratio, 1e-3) << c.name;
        else EXPECT_NEAR(ratio, slope, 1e-6 * slope) << c.name;
    } else {
        EXPECT_GT(ratio, ratio_far) << c.name << " rejects a slope that does not diverge";
    }
}

INSTANTIATE_TEST_SUITE_P(AllModels, ModelProperties,
                         ::testing::ValuesIn(isotherm_reference::cases()),
                         [](const ::testing::TestParamInfo<Case>& info) {
                             return std::string(info.param.name);
                         });

// Identities between models. Each relates a limiting parameter value of one
// model to another model, so an error in either equation breaks it.
template<class A, class B>
void expect_same(const A& a, const B& b, std::initializer_list<Real> xs) {
    for (const Real x : xs) {
        const Real qa = isotherm::evaluate(a, x), qb = isotherm::evaluate(b, x);
        const Real da = isotherm::derivative(a, x), db = isotherm::derivative(b, x);
        EXPECT_NEAR(qa, qb, 1e-13 * std::abs(qb)) << "x = " << x;
        EXPECT_NEAR(da, db, 1e-12 * std::abs(db)) << "x = " << x;
    }
}

TEST(ModelIdentities, FrumkinWithoutInteractionIsLangmuir) {
    expect_same(m::Frumkin{4.1, 0.7, 0.0}, m::Langmuir{4.1, 0.7}, {1e-8, 0.3, 2.0, 40.0});
}

TEST(ModelIdentities, KiselevWithoutAssociationIsLangmuir) {
    expect_same(m::Kiselev{5.0, 0.8, 0.0}, m::Langmuir{5.0, 0.8}, {1e-8, 0.3, 2.0, 40.0});
}

TEST(ModelIdentities, BingelWaltonWithoutClusteringIsJovanovic) {
    expect_same(m::BingelWalton{4.0, 0.35, 0.0}, m::Jovanovic{4.0, 0.35}, {1e-8, 0.3, 2.0, 40.0});
}

TEST(ModelIdentities, RedlichPetersonWithUnitExponentIsLangmuir) {
    // q = A C/(1 + B C) is Langmuir with q_max = A/B and K = B.
    expect_same(m::RedlichPeterson{5.0, 0.65, 1.0}, m::Langmuir{5.0 / 0.65, 0.65}, {1e-8, 0.3, 2.0, 40.0});
}

TEST(ModelIdentities, VirialWithZeroCoefficientsIsHenry) {
    expect_same(m::Virial{1.3, 0.0, 0.0, 0.0}, m::Henry{1.3}, {1e-8, 0.3, 2.0, 40.0});
}

TEST(ModelIdentities, HalseyIsFrenkelHalseyHillAtUnitSaturation) {
    expect_same(m::Halsey{3.0, 2.3}, m::FrenkelHalseyHill{std::pow(3.0, 1.0 / 2.3), 1.0, 2.3},
                {1e-10, 0.2, 0.7, 0.99});
}

TEST(ModelIdentities, HeterogeneityLimitsAreLangmuir) {
    const m::Langmuir langmuir{5.0, 0.65};
    const std::initializer_list<Real> xs{1e-8, 0.3, 2.0, 40.0};
    expect_same(m::Unilan{5.0, 0.65, 0.0}, langmuir, xs);
    expect_same(m::ValenzuelaMyers{5.0, 1.0 / 0.65, 0.0}, langmuir, xs);
    expect_same(m::OBrienMyers{5.0, 0.65, 0.0}, langmuir, xs);
    expect_same(m::ViethSladek{5.0, 0.65, 0.0}, langmuir, xs);
    expect_same(m::FloryHugginsVST{5.0, 5.0 * 0.65, 0.0}, langmuir, xs);
    // Radke-Prausnitz III with n = 0: A K C/(C + K) is Langmuir(A K, 1/K).
    expect_same(m::RadkePrausnitsIII{5.0, 0.65, 0.0}, m::Langmuir{5.0 * 0.65, 1.0 / 0.65}, xs);
}

TEST(ModelIdentities, MarczewskiJaroniecWithUnitMIsToth) {
    // q_max (K C)/(1 + (K C)^n)^(1/n) = Toth(q_max, K^n, n).
    expect_same(m::MarczewskiJaroniec{5.0, 0.65, 0.6, 1.0}, m::Toth{5.0, std::pow(0.65, 0.6), 0.6},
                {1e-8, 0.3, 2.0, 40.0});
}

TEST(ModelIdentities, AntiLangmuirWithoutCurvatureIsHenry) {
    expect_same(m::AntiLangmuir{1.6, 0.0}, m::Henry{1.6}, {1e-8, 0.3, 2.0, 40.0});
}

TEST(ModelIdentities, ThermalImplicitModelsWithoutInteraction) {
    constexpr Real temperature = 298.15;
    const m::FowlerGuggenheim fg{5.0, 0.8, 0.0};
    const m::HillDeBoer hdb{5.0, 0.8, 0.0};
    const m::Langmuir langmuir{5.0, 0.8};
    const m::Volmer volmer{5.0, 0.8};
    for (const Real x : {1e-8, 0.3, 2.0, 40.0}) {
        EXPECT_NEAR(isotherm::evaluate(fg, x, temperature), isotherm::evaluate(langmuir, x),
                    1e-13 * isotherm::evaluate(langmuir, x));
        EXPECT_NEAR(isotherm::evaluate(hdb, x, temperature), isotherm::evaluate(volmer, x),
                    1e-13 * isotherm::evaluate(volmer, x));
        EXPECT_NEAR(isotherm::derivative(fg, x, temperature), isotherm::derivative(langmuir, x),
                    1e-12 * isotherm::derivative(langmuir, x));
        EXPECT_NEAR(isotherm::derivative(hdb, x, temperature), isotherm::derivative(volmer, x),
                    1e-12 * isotherm::derivative(volmer, x));
    }
}

TEST(ModelIdentities, DubininAstakhovWithExponentTwoIsDubininRadushkevich) {
    constexpr Real beta = 1e-6, temperature = 298.15;
    const Real rt = isotherm::molar_gas_constant() * temperature;
    const m::DubininRadushkevich dr{2.7, beta};
    const m::DubininAstakhov da{2.7, beta * rt * rt, 2.0};
    for (const Real x : {1e-3, 0.05, 0.3, 0.8, 0.999}) {
        EXPECT_NEAR(isotherm::evaluate(dr, x, temperature), isotherm::evaluate(da, x),
                    1e-13 * isotherm::evaluate(da, x));
        EXPECT_NEAR(isotherm::derivative(dr, x, temperature), isotherm::derivative(da, x),
                    1e-12 * isotherm::derivative(da, x));
    }
}

// Boundaries of the admissible domains: the last admissible value is accepted
// and the first inadmissible one rejected.
TEST(ModelDomains, CriticalInteractionParameters) {
    constexpr Real temperature = 298.15;
    const Real rt = isotherm::molar_gas_constant() * temperature;
    EXPECT_NO_THROW(m::Frumkin(4.1, 0.7, -10.0));
    EXPECT_NO_THROW(m::Frumkin(4.1, 0.7, 3.999));
    EXPECT_THROW(m::Frumkin(4.1, 0.7, 4.0), isotherm::isotherm_error);
    EXPECT_NO_THROW(static_cast<void>(isotherm::evaluate(m::FowlerGuggenheim{5, 0.8, -3.99 * rt}, 1.0, temperature)));
    EXPECT_THROW(static_cast<void>(isotherm::evaluate(m::FowlerGuggenheim{5, 0.8, -4.0 * rt}, 1.0, temperature)),
                 isotherm::isotherm_error);
    EXPECT_NO_THROW(static_cast<void>(isotherm::evaluate(m::HillDeBoer{5, 0.8, 6.74 * rt}, 1.0, temperature)));
    EXPECT_THROW(static_cast<void>(isotherm::evaluate(m::HillDeBoer{5, 0.8, 6.75 * rt}, 1.0, temperature)),
                 isotherm::isotherm_error);
    EXPECT_NO_THROW(m::BingelWalton(4.0, 0.35, -0.349));
    EXPECT_THROW(m::BingelWalton(4.0, 0.35, -0.35), isotherm::isotherm_error);
    EXPECT_THROW(m::Kiselev(5.0, 0.8, -0.1), isotherm::isotherm_error);
}

TEST(ModelDomains, VirialMonotonicityCondition) {
    EXPECT_NO_THROW(m::Virial(1.0, -0.3, 0.05, 0.01));
    EXPECT_NO_THROW(m::Virial(1.0, 0.25, 0.0, 0.01));
    EXPECT_NO_THROW(m::Virial(1.0, -1.0, 0.0, 0.1));       // min of g = 1 - q + 0.3 q^3 is 0.30
    EXPECT_THROW(m::Virial(1.0, -3.0, 0.0, 0.1), isotherm::isotherm_error);  // min of g is -2.65
    EXPECT_THROW(m::Virial(1.0, 0.25, 0.045, -0.01), isotherm::isotherm_error);
    EXPECT_THROW(m::Virial(1.0, 0.25, -0.01, 0.0), isotherm::isotherm_error);
    EXPECT_THROW(m::Virial(1.0, -0.1, 0.0, 0.0), isotherm::isotherm_error);
}

TEST(ModelDomains, RangesOfTheOriginalForms) {
    EXPECT_NO_THROW(m::RadkePrausnitsIII(5.0, 0.65, 1.0));
    EXPECT_THROW(m::RadkePrausnitsIII(5.0, 0.65, 1.01), isotherm::isotherm_error);
    EXPECT_NO_THROW(m::MarczewskiJaroniec(5.0, 0.65, 1.0, 1.0));
    EXPECT_THROW(m::MarczewskiJaroniec(5.0, 0.65, 1.01, 0.5), isotherm::isotherm_error);
    EXPECT_THROW(m::MarczewskiJaroniec(5.0, 0.65, 0.5, 1.01), isotherm::isotherm_error);
    EXPECT_NO_THROW(m::FloryHugginsVST(4.2, 1.3, -0.99));
    EXPECT_THROW(m::FloryHugginsVST(4.2, 1.3, -1.0), isotherm::isotherm_error);
    EXPECT_THROW(m::Unilan(5.0, 0.65, -0.1), isotherm::isotherm_error);
    EXPECT_THROW(m::OBrienMyers(5.0, 0.65, 1.0), isotherm::isotherm_error);
}

TEST(ModelDomains, ExponentsThatWouldMakeTheIsothermDecrease) {
    EXPECT_NO_THROW(m::RedlichPeterson(5.0, 0.65, 1.0));
    EXPECT_THROW(m::RedlichPeterson(5.0, 0.65, 1.01), isotherm::isotherm_error);
    EXPECT_THROW(m::Khan(5.0, 0.65, 1.01), isotherm::isotherm_error);
    EXPECT_THROW(m::RadkePrausnitsI(5.0, 0.65, 1.01), isotherm::isotherm_error);
    EXPECT_THROW(m::RadkePrausnitsII(5.0, 0.65, 1.01), isotherm::isotherm_error);
    EXPECT_THROW(m::FritzSchlunder(0.9, 0.65, 1.01), isotherm::isotherm_error);
    EXPECT_THROW(m::FritzSchlunderIV(71.3, 0.357, 0.6, 0.7), isotherm::isotherm_error);
    EXPECT_THROW(m::FritzSchlunderV(6.0, 0.2, 0.09, 0.02, 0.07), isotherm::isotherm_error);
}

} // namespace
