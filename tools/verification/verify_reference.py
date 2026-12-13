#!/usr/bin/env python3
#==============================================================================
# Name        : verify_reference.py
# Authors     : Joao Flavio Vasconcellos
# Version     : 2.1.0
# Description : Independent 160-digit reference and point-by-point comparison.
#
# Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
# Licence     : MIT License (see LICENSE.txt)
# SPDX-License-Identifier: MIT
#==============================================================================

"""Independent 160-digit reference for Isotherm++ uptake and dq/dx.

Every model is written from the equation printed in the scientific manual,
not from the C++ source. Explicit models are evaluated directly and
differentiated numerically in 160-digit arithmetic (mpmath.diff). Implicit
models are solved by bisection on a logistic or logarithmic variable and
polished by Newton iterations; their derivative is (dq/dv)/(dx/dv), with
dx/dv obtained by mpmath.diff of the explicit inverse relation x(v).
The library results are read from the C++ driver and compared point by point.
"""
import json
import subprocess
import sys
from mpmath import mp, mpf, exp, log, log10, sqrt, diff, e

mp.dps = 160
R = mpf("8.31446261815324")
T0 = 298.15

POS = [f"1e{k}" for k in range(-20, 7)]


def bounded(upper, top=(0.3, 0.5, 0.7, 0.9, 0.99, 0.999)):
    pts = [upper * 10.0 ** k for k in range(-20, 0)] + [upper * f for f in top]
    return [repr(p) for p in pts]


TEMPS = ["250", "275", "298.15", "325", "350", "400"]
L = lambda v: mpf(v)

# ---------------------------------------------------------------- explicit
EXPL = {
    "Henry": (lambda x: L(1.25) * x, POS),
    "AntiLangmuir": (lambda x: L(1.6) * x / (1 - L(0.12) * x), bounded(1 / 0.12)),
    "Freundlich": (lambda x: L(1.4) * x ** (1 / L(2.0)), POS),
    "Halsey": (lambda x: (L(3.0) / (-log(x))) ** (1 / L(2.3)), bounded(1.0)),
    "HarkinJura": (lambda x: sqrt(L(1.7) / (L(1.2) - log10(x))), bounded(10 ** 1.2)),
    "Jovanovic": (lambda x: L(2.5) * (1 - exp(-L(0.35) * x)), POS),
    "Langmuir": (lambda x: L(1.87902) * L(0.698076) * x / (1 + L(0.698076) * x), POS),
    "Aranovich": (lambda x: L(3.5) * L(0.8) * x / ((1 + L(0.8) * x) * (1 - x) ** L(0.5)), bounded(1.0)),
    "BingelWalton": (lambda x: L(4) * (1 - exp(-(L(0.35) + L(0.8)) * x)) /
                     (1 + (L(0.8) / L(0.35)) * exp(-(L(0.35) + L(0.8)) * x)), POS),
    "BingelWaltonNegativeB": (lambda x: L(4) * (1 - exp(-(L(0.35) + L(-0.2)) * x)) /
                              (1 + (L(-0.2) / L(0.35)) * exp(-(L(0.35) + L(-0.2)) * x)), POS),
    "MarczewskiJaroniecToth": (lambda x: L(5) * ((L(0.65) * x) ** L(0.6) / (1 + (L(0.65) * x) ** L(0.6))) ** (1 / L(0.6)), POS),
    "RadkePrausnitsIIILangmuir": (lambda x: L(5) * L(0.65) * x / (x + L(0.65)), POS),
    "BrouersSotolongo": (lambda x: L(5) * (1 - exp(-L(0.65) * x ** L(1.3))), POS),
    "BrunauerEmmettTeller": (lambda x: L(5) * L(2) * x / ((L(8) - x) * (1 + (L(2) - 1) * x / L(8))), bounded(8.0)),
    "DubininAstakhov": (lambda x: L(4.8) * exp(-L(0.3) * (-log(x)) ** L(2)), bounded(1.0)),
    "FrenkelHalseyHill": (lambda x: L(2.4) * log(L(1.2) / x) ** (-1 / L(2.5)), bounded(1.2)),
    "FritzSchlunder": (lambda x: L(0.9) * L(0.65) * x / (1 + L(0.9) * x ** L(0.85)), POS),
    "GAB": (lambda x: L(3.4) * L(1.8) * L(0.72) * x /
            ((1 - L(0.72) * x) * (1 - L(0.72) * x + L(1.8) * L(0.72) * x)), bounded(1.0)),
    "Hill": (lambda x: L(5) * x ** L(1.4) / (L(1.2) + x ** L(1.4)), POS),
    "HollKrich": (lambda x: L(5) * L(0.65) * x ** L(1.3) / (1 + L(0.65) * x ** L(1.3)), POS),
    "Khan": (lambda x: L(5) * L(0.65) * x / (1 + L(0.65) * x) ** L(0.85), POS),
    "KobleCorrigan": (lambda x: L(5) * x ** L(1.3) / (1 + L(0.65) * x ** L(1.3)), POS),
    "LangmuirFreundlich": (lambda x: L(5) * L(0.65) * x ** L(1.3) / (1 + L(0.65) * x ** L(1.3)), POS),
    "MacMillanTeller": (lambda x: L(5) * (L(0.7) / log(L(8) / x)) ** (1 / mpf(3)), bounded(8.0)),
    "OBrienMyers": (lambda x: L(4.5) * (L(0.7) * x / (1 + L(0.7) * x) + L(0.5) ** 2 * L(0.7) * x *
                    (1 - L(0.7) * x) / (2 * (1 + L(0.7) * x) ** 3)), POS),
    "Quadratic": (lambda x: L(4) * x * (L(0.8) + 2 * L(0.16) * x) / (1 + L(0.8) * x + L(0.16) * x ** 2), POS),
    "RadkePrausnitsI": (lambda x: L(5) * L(0.65) * x / (1 + L(0.65) * x) ** L(0.85), POS),
    "RadkePrausnitsII": (lambda x: L(5) * L(0.65) * x / (1 + L(0.65) * x ** L(0.85)), POS),
    "RadkePrausnitsIII": (lambda x: L(5) * L(0.65) * x ** L(0.7) / (1 + L(0.65) * x ** (L(0.7) - 1)), POS),
    "RedlichPeterson": (lambda x: L(5) * x / (1 + L(0.65) * x ** L(0.85)), POS),
    "Sips": (lambda x: L(5) * (L(0.65) * x) ** (1 / L(1.3)) / (1 + (L(0.65) * x) ** (1 / L(1.3))), POS),
    "Toth": (lambda x: L(5) * x / (1 / L(0.65) + x ** L(1.3)) ** (1 / L(1.3)), POS),
    "Unilan": (lambda x: L(5) / (2 * L(0.7)) * log((1 + L(0.65) * x * exp(L(0.7))) /
                                                (1 + L(0.65) * x * exp(-L(0.7)))), POS),
    "ValenzuelaMyers": (lambda x: L(5) / (2 * L(0.7)) * log((L(0.65) + x * exp(L(0.7))) /
                                                         (L(0.65) + x * exp(-L(0.7)))), POS),
    "ViethSladek": (lambda x: L(0.2) * x + L(5) * L(0.65) * x / (1 + L(0.65) * x), POS),
    "Baudu": (lambda x: L(1.95325) * L(0.513664) * x ** (1 - L(0.0435246) + L(0.00605498)) /
              (1 + L(0.513664) * x ** (1 - L(0.0435246))), POS),
    "DualSiteLangmuir": (lambda x: L(2.5) * L(0.85) * x / (1 + L(0.85) * x) +
                         L(1.5) * L(0.15) * x / (1 + L(0.15) * x), POS),
    "FritzSchlunderIV": (lambda x: L(71.3166) * x ** L(0.779255) / (1 + L(0.357335) * x ** L(0.669959)), POS),
    "JensenSeaton": (lambda x: L(1.4) * x * (1 + (L(1.4) * x / (L(3) * (1 + L(0.18) * x))) ** L(1.4)) ** (-1 / L(1.4)), POS),
    "MarczewskiJaroniec": (lambda x: L(4.99159) * ((L(0.240965) * x) ** L(0.0686414) /
                           (1 + (L(0.240965) * x) ** L(0.0686414))) ** (L(0.0818727) / L(0.0686414)), POS),
    "FritzSchlunderV": (lambda x: L(6.05758) * x ** L(0.0746286) / (L(0.217337) + L(0.0885359) * x ** L(0.0169304)), POS),
    "TripleSiteLangmuir": (lambda x: sum(qi * ki * x / (1 + ki * x) for qi, ki in
                           ((L(1.5), L(0.9)), (L(2.1), L(0.3)), (L(0.7), L(0.08)))), POS),
    # Temperature is the independent variable (water activity is stored).
    "Henderson": (lambda t: (-log(1 - L(0.65)) / (L(0.015) * t)) ** (1 / L(1.7)), TEMPS),
    "Smith": (lambda t: (L(1.4) + L(-0.001) * t) - L(0.55) * log(1 - L(0.5)), TEMPS),
}

# Thermal explicit models: f(x, T)
THERMAL_EXPL = {
    "DubininRadushkevich": (lambda x, t: L(2.7) * exp(-L(1e-6) * (R * t * log(1 / x)) ** 2), bounded(1.0) + ["1.0"]),
    "DubininRadushkevichLiquid": (lambda x, t: L(2.7) * exp(-L(1e-6) * (R * t * log(1 + 1 / x)) ** 2), POS),
    "Temkin": (lambda x, t: R * t / L(1800.0) * log(L(4.0) * x),
               [repr(0.25 * f) for f in (1.001, 1.01, 1.1, 2, 10, 1e2, 1e3, 1e6, 1e9)]),
    "Oswin": (lambda x, t: (L(2.0) + L(-0.002) * t) * (x / (1 - x)) ** (1 / (L(1.7) + L(0.001) * t)), bounded(1.0)),
}

# ---------------------------------------------------------------- implicit
# Each entry: inverse map x(v, T), q(v), variable type, grid.
# 'theta': v = coverage in (0,1); 'logq': v = ln q.
def logistic(s):
    return 1 / (1 + exp(-s))


IMPL = {
    "Elovich": (lambda th, t: th * exp(th) / L(0.8), lambda th: L(2.4) * th, "theta",
                bounded(float(e) / 0.8)),
    "Volmer": (lambda th, t: th / (L(0.7) * (1 - th)) * exp(th / (1 - th)), lambda th: L(4.5) * th, "theta", POS),
    "FloryHuggins": (lambda th, t: th / (L(0.55) * (1 - th) ** L(1.4)), lambda th: L(4.2) * th, "theta", POS),
    "FloryHugginsVST": (lambda th, t: L(4.2) / L(1.3) * th / (1 - th) * exp(L(0.35) ** 2 * th / (1 + L(0.35) * th)),
                        lambda th: L(4.2) * th, "theta", POS),
    "FowlerGuggenheim": (lambda th, t: th / ((1 - th) * L(0.8)) * exp(L(900) * th / (R * t)),
                         lambda th: L(5) * th, "theta", POS),
    "Frumkin": (lambda th, t: th / (L(0.7) * (1 - th)) * exp(-L(1) * th), lambda th: L(4.1) * th, "theta", POS),
    "HillDeBoer": (lambda th, t: th / (L(0.8) * (1 - th)) * exp(th / (1 - th) - L(900) * th / (R * t)),
                   lambda th: L(5) * th, "theta", POS),
    "Kiselev": (lambda th, t: th / (L(0.8) * (1 + L(0.6) * th) * (1 - th)), lambda th: L(5) * th, "theta", POS),
    # Parameter sets admitted by the domains of version 2.1.0.
    "FrumkinRepulsive": (lambda th, t: th / (L(0.7) * (1 - th)) * exp(L(1.5) * th), lambda th: L(4.1) * th, "theta", POS),
    "FowlerGuggenheimAttractive": (lambda th, t: th / ((1 - th) * L(0.8)) * exp(L(-6000) * th / (R * t)),
                                   lambda th: L(5) * th, "theta", POS),
    "HillDeBoerStrong": (lambda th, t: th / (L(0.8) * (1 - th)) * exp(th / (1 - th) - L(14000) * th / (R * t)),
                         lambda th: L(5) * th, "theta", POS),
    "KiselevNoAssociation": (lambda th, t: th / (L(0.8) * (1 - th)), lambda th: L(5) * th, "theta", POS),
    "FloryHugginsVSTNegativeAlpha": (lambda th, t: L(4.2) / L(1.3) * th / (1 - th) * exp(L(-0.5) ** 2 * th / (1 + L(-0.5) * th)),
                                     lambda th: L(4.2) * th, "theta", POS),
    "VirialSigned": (lambda lq, t: exp(lq) * exp(L(-0.3) * exp(lq) + L(0.05) * exp(2 * lq) + L(0.01) * exp(3 * lq)),
                     lambda lq: exp(lq), "logq", POS),
    "Jossens": (lambda lq, t: exp(lq) / L(5) * exp(L(0.65) * exp(L(1.15) * lq)), lambda lq: exp(lq), "logq", POS),
    "Virial": (lambda lq, t: exp(lq) / L(1) * exp(L(0.25) * exp(lq) + L(0.045) * exp(2 * lq) + L(0.01) * exp(3 * lq)),
               lambda lq: exp(lq), "logq", POS),
    "WeberVanVliet": (lambda lq, t: L(0.087093) * exp((L(3.19814) * exp(L(0.0647897) * lq) + L(0.769393)) * lq),
                      lambda lq: exp(lq), "logq", POS),
}


def wilson_x(th, t):
    l1v, lv1 = L(0.9), L(1.1)
    u = 1 - (1 - lv1) * th
    v = l1v + (1 - l1v) * th
    lnf = log(l1v) + log(u) - log(v) - lv1 * (1 - lv1) * th / u - (1 - l1v) * th / v
    return L(4) / L(1.2) * th / (1 - th) * exp(lnf)


IMPL["WilsonVST"] = (wilson_x, lambda th: L(4) * th, "theta", POS)

THERMAL = {"DubininRadushkevich", "DubininRadushkevichLiquid", "Temkin", "Oswin", "FowlerGuggenheim",
           "HillDeBoer", "FowlerGuggenheimAttractive", "HillDeBoerStrong"}


def solve(xfun, x, t, kind):
    """Return v with x(v)=x; bisection on s, then Newton polishing."""
    lx = log(x)
    if kind == "theta":
        g = lambda s: log(xfun(logistic(s), t)) - lx
        lo, hi = mpf(-250), mpf(250)
    else:
        g = lambda s: log(xfun(s, t)) - lx
        lo, hi = mpf(-700), mpf(700)
    for _ in range(400):
        mid = (lo + hi) / 2
        if g(mid) < 0:
            lo = mid
        else:
            hi = mid
    s = mp.findroot(g, (lo + hi) / 2)
    return logistic(s) if kind == "theta" else s


def reference(name, xs, t):
    out = []
    for xs_ in xs:
        x = mpf(float(xs_))
        if name in EXPL:
            f = EXPL[name][0]
            q, d = f(x), diff(f, x)
        elif name in THERMAL_EXPL:
            f = THERMAL_EXPL[name][0]
            q, d = f(x, t), diff(lambda y: f(y, t), x)
        else:
            xf, qf, kind, _ = IMPL[name]
            v = solve(xf, x, t, kind)
            q = qf(v)
            d = diff(qf, v) / diff(lambda w: xf(w, t), v)
        out.append((xs_, q, d))
    return out


def grids():
    for name, (_, g) in EXPL.items():
        yield name, 0.0, g
    for name, (_, g) in THERMAL_EXPL.items():
        yield name, T0, g
    for name, val in IMPL.items():
        yield name, (T0 if name in THERMAL else 0.0), val[3]


def main(driver):
    jobs = list(grids())
    lines = "\n".join(f"{n} {t!r} " + " ".join(g) for n, t, g in jobs) + "\n"
    res = subprocess.run([driver], input=lines, capture_output=True, text=True, check=True)
    lib = {}
    for ln in res.stdout.splitlines():
        n, xs_, q, d = ln.split()
        lib[(n, xs_)] = (q, d)
    rows = []
    for n, t, g in jobs:
        for xs_, q, d in reference(n, g, mpf(t)):
            ql, dl = lib[(n, xs_)]
            uf = abs(q) < mpf("2.2250738585072014e-308")
            rows.append({
                "underflow": bool(uf),
                "model": n, "x": xs_,
                "q_ref": mp.nstr(q, 20), "d_ref": mp.nstr(d, 20),
                "q_lib": ql, "d_lib": dl,
                "eq": (0.0 if mpf(ql) == 0 else 1.0) if uf and ql != "ERR" else None if ql == "ERR" else float(abs(mpf(ql) - q) / abs(q)) if q != 0 else float(abs(mpf(ql))),
                "ed": (0.0 if mpf(dl) == 0 else 1.0) if uf and dl != "ERR" else None if dl == "ERR" else float(abs(mpf(dl) - d) / abs(d)) if d != 0 else float(abs(mpf(dl))),
            })
    json.dump(rows, sys.stdout, indent=0)


if __name__ == "__main__":
    main(sys.argv[1])
