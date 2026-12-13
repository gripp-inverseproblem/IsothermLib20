//==============================================================================
// Name        : smoke_main.cpp
// Authors     : Joao Flavio Vasconcellos
// Version     : 2.0.1
// Description : GoogleTest-independent comparison with 160-digit references.
//
// Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
// Licence     : MIT License (see LICENSE.txt)
// SPDX-License-Identifier: MIT
//==============================================================================

//==============================================================================
// C++ standard library headers
//==============================================================================

#include <cstddef>
#include <iostream>

//==============================================================================
// Local headers
//==============================================================================

#include "reference_check.hpp"

int main() {
    std::size_t models = 0, points = 0, failures = 0;
    for (const auto& c : isotherm_reference::cases()) {
        ++models;
        points += c.points.size();
        for (const auto& failure : isotherm_reference::compare(c)) {
            std::cerr << failure << '\n';
            ++failures;
        }
    }
    std::cout << models << " models, " << points << " points, " << failures << " disagreements\n";
    return failures == 0 ? 0 : 1;
}
