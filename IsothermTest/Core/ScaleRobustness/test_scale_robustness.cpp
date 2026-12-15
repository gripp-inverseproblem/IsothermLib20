//==============================================================================
// Name        : test_scale_robustness.cpp
// Authors     : Joao Flavio Vasconcellos
// Description : Results at arguments whose intermediates leave the double range.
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
#include <functional>
#include <limits>
#include <random>
#include <string>
#include <variant>

//==============================================================================
// Isotherm++ headers
//==============================================================================

#include "isotherm/isotherm.hpp"

//==============================================================================
// GoogleTest headers
//==============================================================================

#include <gtest/gtest.h>

//==============================================================================
// Test suite: scale robustness
//==============================================================================

namespace {

namespace m = isotherm::models;
using isotherm::Real;

using AnyModel = std::variant<m::Langmuir, m::Freundlich, m::DubininRadushkevich, m::Toth, m::Khan,
                              m::RadkePrausnitsI, m::Hill, m::Sips, m::Unilan, m::Virial, m::KobleCorrigan,
                              m::HollKrich, m::LangmuirFreundlich, m::Quadratic, m::OBrienMyers,
                              m::JensenSeaton, m::DualSiteLangmuir, m::RedlichPeterson, m::FowlerGuggenheim,
                              m::Kiselev>;

struct ScaleCase {
    const char* name;
    std::function<AnyModel()> make;
    Real x;
    Real temperature;
    bool thermal;
    bool slope;
    Real reference;
};

// Each argument makes a product or power in the direct formula overflow or
// underflow although the exact result, computed in 400-digit arithmetic, is
// representable. Before version 2.1.0 these cases returned zero silently or
// threw non_finite_result.
const ScaleCase cases[] = {
#include "scale_cases.inc"
};

Real evaluate_case(const ScaleCase& c) {
    return std::visit([&](const auto& model) -> Real {
        using Model = std::decay_t<decltype(model)>;
        if constexpr (isotherm::model_traits<Model>::temperature_dependent) {
            return c.slope ? isotherm::derivative(model, c.x, c.temperature)
                           : isotherm::evaluate(model, c.x, c.temperature);
        } else {
            return c.slope ? isotherm::derivative(model, c.x) : isotherm::evaluate(model, c.x);
        }
    }, c.make());
}

} // namespace

/**
 * @brief Checks each scale-sensitive case against its high-precision reference.
 *
 * Normal results must agree to 1e-12 relative error, which allows for the
 * logarithmic fallback; subnormal results to a few subnormal units.
 */
TEST(ScaleRobustness, RepresentableResultsAreComputed) {
    for (const auto& c : cases) {
        SCOPED_TRACE(c.name);
        Real value = 0.0;
        try {
            value = evaluate_case(c);
        } catch (const isotherm::isotherm_error& error) {
            ADD_FAILURE() << "threw: " << error.what();
            continue;
        }
        if (std::fabs(c.reference) >= std::numeric_limits<Real>::min()) {
            EXPECT_NEAR(value, c.reference, 1e-12 * std::fabs(c.reference));
        } else {
            EXPECT_NEAR(value, c.reference, 4.0 * std::numeric_limits<Real>::denorm_min());
        }
    }
}

/**
 * @brief Coefficient sets accepted before version 2.1.0 although
 *        1 + A q + 2B q^2 + 3C q^3 becomes negative for some q > 0.
 *
 * The stationary point of g sits where the textbook quadratic formula loses
 * all its digits to cancellation.
 */
TEST(ScaleRobustness, VirialRejectsNonMonotoneCoefficients) {
    const std::array<std::array<Real, 3>, 6> rejected{{
        {-20598.165193052813, 366356.88513345824, 7.9596070432560839e-12},
        {-5356842.3385414649, 8675265868.5513897, 0.00011416761129439464},
        {-3197316.2401433606, 21846992242.962856, 2.5620924901404059e-06},
        {-4323022.1612707637, 616248337399.3645, 4.7440574800997737e-08},
        {-2507595039.198174, 242065856633.99887, 1.8359905063633972e-11},
        {-287690.49499354546, 9504575998.0220203, 8.0320693488300763e-08},
    }};
    for (const auto& c : rejected) {
        EXPECT_THROW(m::Virial(1.0, c[0], c[1], c[2]), isotherm::isotherm_error);
    }
}

/**
 * @brief Randomised check of the Virial condition over 24 decades.
 *
 * The minimum of g over q > 0 is evaluated in long double at the stationary
 * points; a set is only counted when the decision is clear-cut (|g| at the
 * minimum above 1e-6), so rounding near the boundary cannot make the test
 * flaky. The 200 000-set comparison against 400-digit arithmetic that found
 * the defect is kept outside the suite, in the audit material.
 */
TEST(ScaleRobustness, VirialConditionOverWideScales) {
    std::mt19937_64 rng(20261215);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    int checked = 0;
    for (int i = 0; i < 20000; ++i) {
        auto draw = [&](double decades) {
            return (u(rng) < 0.5 ? -1.0 : 1.0) * std::pow(10.0, decades * (2.0 * u(rng) - 1.0));
        };
        const double a = draw(12.0), b = draw(12.0), c = std::fabs(draw(12.0));
        // Minimum of g over q > 0, located through the stationary points in long double.
        const long double A = a, B = b, C = c;
        const long double disc = 16.0L * B * B - 36.0L * A * C;
        long double gmin = 1.0L;
        if (disc >= 0.0L) {
            const long double s = std::sqrt(disc);
            const long double t = -0.5L * (4.0L * B + std::copysign(s, 4.0L * B));
            for (long double q : {t / (9.0L * C), A / t}) {
                if (q > 0.0L) gmin = std::min(gmin, 1.0L + q * (A + q * (2.0L * B + q * 3.0L * C)));
            }
        }
        if (std::fabs(gmin) < 1e-6L) continue;
        ++checked;
        if (gmin > 0.0L) {
            EXPECT_NO_THROW(m::Virial(1.0, a, b, c)) << a << ' ' << b << ' ' << c;
        } else {
            EXPECT_THROW(m::Virial(1.0, a, b, c), isotherm::isotherm_error) << a << ' ' << b << ' ' << c;
        }
    }
    EXPECT_GT(checked, 15000);
}
