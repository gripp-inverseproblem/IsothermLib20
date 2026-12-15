#!/usr/bin/env python3
#==============================================================================
# Name        : check_version.py
# Authors     : Joao Flavio Vasconcellos
# Description : Check that every published release number matches version.hpp.
#
# Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
# Licence     : MIT License (see LICENSE.txt)
# SPDX-License-Identifier: MIT
#==============================================================================

"""The release number has one source, src/isotherm/version.hpp; CMake and the
manual read it from there, and CITATION.cff must repeat it."""
import re

from _checks import ROOT, require, success

header = (ROOT / "src/isotherm/version.hpp").read_text(encoding="utf-8")
parts = [re.search(rf"^#define ISOTHERM_VERSION_{p} (\d+)$", header, re.M) for p in ("MAJOR", "MINOR", "PATCH")]
require(all(parts), "version.hpp: missing ISOTHERM_VERSION_MAJOR/MINOR/PATCH")
release = ".".join(m.group(1) for m in parts)
string = re.search(r'inline constexpr std::string_view version = "([^"]+)";', header)
require(string is not None and string.group(1) == release,
        f"version.hpp: isotherm::version does not match the macros ({release})")
citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
cff = re.search(r'^version:\s*"?([^"\s]+)"?\s*$', citation, re.M)
require(cff is not None and cff.group(1) == release, f"CITATION.cff: version is not {release}")
success(f"Release number {release} is consistent")
