//==============================================================================
// Name        : version.hpp
// Authors     : Joao Flavio Vasconcellos
// Description : Single source of the Isotherm++ release number.
//
// Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
// Licence     : MIT License (see LICENSE.txt)
// SPDX-License-Identifier: MIT
//==============================================================================

#pragma once
//==============================================================================
// C++ standard library headers
//==============================================================================
#include <string_view>

// CMakeLists.txt reads the release number from these three lines, and
// tools/check_version.py checks that CITATION.cff and the manual agree.
#define ISOTHERM_VERSION_MAJOR 2
#define ISOTHERM_VERSION_MINOR 1
#define ISOTHERM_VERSION_PATCH 0

namespace isotherm {
/** @brief Release number of the library, for example "2.1.0". */
inline constexpr std::string_view version = "2.1.0";
} // namespace isotherm
