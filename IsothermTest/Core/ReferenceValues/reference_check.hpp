//==============================================================================
// Name        : reference_check.hpp
// Authors     : Joao Flavio Vasconcellos
// Version     : 2.0.1
// Description : Point-by-point comparison with the 160-digit reference values.
//
// Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
// Licence     : MIT License (see LICENSE.txt)
// SPDX-License-Identifier: MIT
//==============================================================================

#pragma once

//==============================================================================
// C++ standard library headers
//==============================================================================

#include <cmath>
#include <exception>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

//==============================================================================
// Local headers
//==============================================================================

#include "reference_values.hpp"

namespace isotherm_reference {

// Relative tolerance for uptake and derivative. The largest deviation found
// when the reference values were generated is below 4e-13.
inline constexpr double kRelativeTolerance = 1e-12;

// A reference value below the smallest normal double cannot be represented
// with full relative accuracy, so it is compared in absolute terms.
inline bool agrees(double value, double reference) {
    if (!std::isfinite(value)) return false;
    constexpr double tiny = std::numeric_limits<double>::min();
    if (std::abs(reference) < tiny) return std::abs(value - reference) <= tiny;
    return std::abs(value - reference) <= kRelativeTolerance * std::abs(reference);
}

// Returns one message per disagreeing point; an empty vector means agreement.
inline std::vector<std::string> compare(const Case& c) {
    std::vector<std::string> failures;
    for (const Point& p : c.points) {
        const auto report = [&](const char* what, double value, double reference) {
            std::ostringstream s;
            s.precision(17);
            s << c.name << " " << what << " at x = " << p.x << ": library " << value
              << ", reference " << reference;
            if (reference != 0.0) s << ", relative error " << std::abs(value - reference) / std::abs(reference);
            failures.push_back(s.str());
        };
        const auto check = [&](const char* what, const auto& f, double reference) {
            try {
                const double value = f(p.x, c.temperature);
                if (!agrees(value, reference)) report(what, value, reference);
            } catch (const std::exception& e) {
                failures.push_back(std::string(c.name) + " " + what + ": exception " + e.what());
            } catch (...) {
                failures.push_back(std::string(c.name) + " " + what + ": library error");
            }
        };
        check("q", c.q, p.q);
        check("dq/dx", c.dqdx, p.dqdx);
    }
    return failures;
}

} // namespace isotherm_reference
