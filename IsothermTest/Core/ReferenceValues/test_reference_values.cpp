//==============================================================================
// Name        : test_reference_values.cpp
// Authors     : Joao Flavio Vasconcellos
// Version     : 2.0.1
// Description : GoogleTest comparison of every model with 160-digit references.
//
// Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
// Licence     : MIT License (see LICENSE.txt)
// SPDX-License-Identifier: MIT
//==============================================================================

//==============================================================================
// C++ standard library headers
//==============================================================================

#include <string>

//==============================================================================
// Local headers
//==============================================================================

#include "reference_check.hpp"

//==============================================================================
// GoogleTest headers
//==============================================================================

#include <gtest/gtest.h>

using isotherm_reference::Case;

class ReferenceValues : public ::testing::TestWithParam<Case> {};

TEST_P(ReferenceValues, UptakeAndDerivativeAgreeWithReference) {
    const Case& c = GetParam();
    ASSERT_FALSE(c.points.empty());
    for (const std::string& failure : isotherm_reference::compare(c)) ADD_FAILURE() << failure;
}

INSTANTIATE_TEST_SUITE_P(AllModels, ReferenceValues,
                         ::testing::ValuesIn(isotherm_reference::cases()),
                         [](const ::testing::TestParamInfo<Case>& info) {
                             return std::string(info.param.name);
                         });
