#!/usr/bin/env python3
#==============================================================================
# Name        : verify_tables.py
# Authors     : Joao Flavio Vasconcellos
# Version     : 2.1.0
# Description : Builds the verification CSV and LaTeX tables.
#
# Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
# Licence     : MIT License (see LICENSE.txt)
# SPDX-License-Identifier: MIT
#==============================================================================

"""Build the verification CSV and LaTeX tables from results.json."""
import csv
import json
import re
import statistics as st
import sys
from mpmath import mpf
from pathlib import Path

import verify_reference as R

U = 2.0 ** -53
rows = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "results.json"))
impl = set(R.IMPL)

# Case metadata: the C++ class, its constructor arguments in the order of
# model_traits::parameter_names and the temperature (0 when not used), so
# that each row can be reproduced without other files.
_registry = {name: (cls, args.replace(" ", "")) for name, cls, args in re.findall(
    r'r\["(\w+)"\] = (?:scalar|thermal)\(m::(\w+)\{([^}]*)\}\);',
    (Path(__file__).resolve().parent / "verify_driver.cpp").read_text())}
_temps = {name: t for name, t, _ in R.grids()}
with open("verification_cases.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["case", "class", "parameters", "temperature_K", "equation"])
    for name in sorted(_registry):
        cls, args = _registry[name]
        w.writerow([name, cls, args.replace(",", ";"), _temps[name],
                    "implicit" if name in impl else "explicit"])

with open("verification_points.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["case", "equation", "x", "q_lib", "q_ref", "rel_err_q",
                "dqdx_lib", "dqdx_ref", "rel_err_dqdx", "below_normal_range",
                "class", "parameters", "temperature_K"])
    for r in rows:
        cls, args = _registry[r["model"]]
        w.writerow([r["model"], "implicit" if r["model"] in impl else "explicit", r["x"],
                    r["q_lib"], r["q_ref"], f"{r['eq']:.3e}", r["d_lib"], r["d_ref"],
                    f"{r['ed']:.3e}", int(r["underflow"]), cls, args.replace(",", ";"),
                    _temps[r["model"]]])


def kappa(r):
    q, d, x = float(mpf(r["q_ref"])), float(mpf(r["d_ref"])), float(r["x"])
    return max(abs(x * d / q), 1.0)


def sci(v):
    if v == 0:
        return "$0$"
    m, e = f"{v:.1e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"


def stats(rs):
    eq = sorted(r["eq"] for r in rs)
    ed = sorted(r["ed"] for r in rs)
    ratio = max(r["eq"] / (kappa(r) * U) for r in rs)
    return len(rs), st.median(eq), eq[-1], st.median(ed), ed[-1], ratio


normal = [r for r in rows if not r["underflow"]]
lines = [
    r"\begin{table}[t]",
    r"\centering",
    r"\caption{Relative errors of uptake $q$ and concentration derivative $q'=\mathrm{d}q/\mathrm{d}C$ "
    r"against independent 160-digit reference solutions. $u=2^{-53}$ is the unit roundoff and "
    r"$\kappa=\max(1,|C\,q'/q|)$ the condition number of $q$ with respect to the independent variable.}",
    r"\label{tab:verification}",
    r"\begin{tabular}{lrccccc}",
    r"\hline",
    r"Equation type & Points & \multicolumn{2}{c}{Uptake $q$} & \multicolumn{2}{c}{Derivative $q'$} & "
    r"$\max E_q/(\kappa u)$\\",
    r" & & median & max & median & max & \\",
    r"\hline",
]
for label, sel in (("Explicit", lambda m: m not in impl), ("Implicit", lambda m: m in impl)):
    n, mq, xq, md, xd, ratio = stats([r for r in normal if sel(r["model"])])
    lines.append(f"{label} & {n} & {sci(mq)} & {sci(xq)} & {sci(md)} & {sci(xd)} & {ratio:.0f}\\\\")
n_uf = sum(r["underflow"] for r in rows)
lines += [r"\hline", r"\end{tabular}", r"\end{table}"]
open("verification_summary.tex", "w").write("\n".join(lines) + "\n")

# Per-model table for the supplementary material.
models = []
for name in dict.fromkeys(r["model"] for r in rows):
    rs = [r for r in normal if r["model"] == name]
    xs = [float(r["x"]) for r in rows if r["model"] == name]
    models.append((name, "implicit" if name in impl else "explicit", len(rs),
                   min(xs), max(xs), max(r["eq"] for r in rs), max(r["ed"] for r in rs)))
models.sort(key=lambda m: (m[1], m[0]))
sup = [
    r"\begin{longtable}{llrccc}",
    r"\caption{Maximum relative errors for each model against 160-digit references. "
    r"Points with a reference uptake below the smallest normal double are excluded; "
    r"the library returns zero there. For the Henderson and Smith models the independent "
    r"variable is temperature in kelvin and the derivative is taken with respect to it.}\label{tab:verification_models}\\",
    r"\hline",
    r"Model & Equation & Points & Range of $x$ & $\max E_q$ & $\max E_{q'}$\\",
    r"\hline\endfirsthead",
    r"\hline",
    r"Model & Equation & Points & Range of $x$ & $\max E_q$ & $\max E_{q'}$\\",
    r"\hline\endhead",
]
for m in models:
    rng = f"[{sci(m[3])}, {sci(m[4])}]".replace("$, $", "$, $")
    sup.append(f"{m[0]} & {m[1]} & {m[2]} & {rng} & {sci(m[5])} & {sci(m[6])}\\\\")
sup += [r"\hline", r"\end{longtable}"]
open("verification_models.tex", "w").write("\n".join(sup) + "\n")
print(f"{len(rows)} points, {n_uf} below the normal range, {len(models)} models")
