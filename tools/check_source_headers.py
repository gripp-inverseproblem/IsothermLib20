#!/usr/bin/env python3
#==============================================================================
# Name        : check_source_headers.py
# Authors     : Joao Flavio Vasconcellos
# Description : Verify standard provenance headers in reviewed files.
#
# Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
# Licence     : MIT License (see LICENSE.txt)
# SPDX-License-Identifier: MIT
#==============================================================================

"""Check mandatory source provenance metadata in reviewed source files."""
import re

from _checks import ROOT, require, success

keys = ("Name", "Authors", "Description", "Copyright", "Licence", "SPDX-License-Identifier")
paths = list((ROOT / "src/isotherm").rglob("*.hpp"))
paths += list((ROOT / "Examples").rglob("*.cpp"))
paths += list((ROOT / "Examples").rglob("plot.py"))
paths += list((ROOT / "IsothermTest").rglob("*.cpp"))
paths += list((ROOT / "docs/scientific_catalogue").rglob("*.rst"))
require(bool(paths), "No source files found")
version_line = re.compile(r"^\W*Version\s+:", re.M)
for path in paths:
    heading = path.read_text(encoding="utf-8")[:1400]
    for key in keys:
        require(key in heading, f"{path.relative_to(ROOT)}: missing {key}")
    # The release number lives only in src/isotherm/version.hpp.
    require(not version_line.search(heading), f"{path.relative_to(ROOT)}: per-file Version line")
# Every public header must be safe to include more than once.
for path in (ROOT / "src/isotherm").rglob("*.hpp"):
    require("#pragma once" in path.read_text(encoding="utf-8"), f"{path.relative_to(ROOT)}: missing #pragma once")
success(f"Source-header fields present in {len(paths)} checked files")
