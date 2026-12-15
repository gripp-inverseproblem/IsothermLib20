#!/usr/bin/env python3
#==============================================================================
# Name        : scale_cases.py
# Authors     : Joao Flavio Vasconcellos
# Description : High-precision references for the scale-robustness tests.
#
# Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
# Licence     : MIT License (see LICENSE.txt)
# SPDX-License-Identifier: MIT
#==============================================================================

"""Write IsothermTest/Core/ScaleRobustness/scale_cases.hpp.

Each case is an argument at which an intermediate of the direct formula
leaves the double range although the exact result is representable. The
references are computed in 400-digit arithmetic from the equations of the
scientific manual, with every input taken as the exact binary64 value.
"""
from pathlib import Path
from mpmath import mp, mpf, exp, log, log1p, diff, lambertw

mp.dps = 400
R = mpf("8.31446261815324")
ROOT = Path(__file__).resolve().parents[2]
F = lambda v: mpf(float(v))


def coverage_root(lnx_of_s, x):
    """Solve ln x(s) = ln x for s, theta = 1/(1 + e^-s), by bisection then Newton."""
    target = log(F(x))
    lo, hi = mpf(-5000), mpf(5000)
    for _ in range(600):
        mid = (lo + hi) / 2
        if lnx_of_s(mid) < target:
            lo = mid
        else:
            hi = mid
    return mp.findroot(lambda s: lnx_of_s(s) - target, (lo + hi) / 2)


def implicit_slope(lnx_of_s, q_of_s, x):
    s = coverage_root(lnx_of_s, x)
    return diff(q_of_s, s) / (diff(lnx_of_s, s) * F(x))


def lg(s):
    return 1 / (1 + exp(-s))


# (name, C++ constructor, argument, temperature or None, quantity, exact function of x)
def cases():
    out = []
    add = lambda *c: out.append(c)
    add("LangmuirUptakeUnderflow", "m::Langmuir{1e200, 1e-200}", "1e-200", None, "q",
        lambda x, q=F(1e200), k=F(1e-200): q * k * x / (1 + k * x))
    add("LangmuirSlopeOverflow", "m::Langmuir{1e300, 1e200}", "1e110", None, "d",
        lambda x, q=F(1e300), k=F(1e200): q * k / (1 + k * x) ** 2)
    add("FreundlichSlopeUnderflow", "m::Freundlich{1.0, 0.5}", "1e-200", None, "d", lambda x: 2 * x)
    beta, temp = F(1e-6), F(300)
    xdr = float(exp(-(800 / beta) ** mpf(0.5) / (R * temp)))
    add("DubininRadushkevichUptakeUnderflow", "m::DubininRadushkevich{1e200, 1e-6}", repr(xdr), "300.0", "q",
        lambda x, b=beta, t=temp: F(1e200) * exp(-b * (R * t * log(1 / x)) ** 2))
    tp = [F(1.8586777738380342), F(0.59277293390915442), F(2.8393357325237552)]
    add("TothUptakeOverflow", "m::Toth{1.8586777738380342, 0.59277293390915442, 2.8393357325237552}", "1e110", None, "q",
        lambda x: tp[0] * x / (1 / tp[1] + x ** tp[2]) ** (1 / tp[2]))
    # K x^n overflows while ln K + n ln x is moderate, so the factor 1/n of the
    # logarithmic form matters.
    add("TothFallbackModerateArgument", "m::Toth{1.0, 1e-318, 4.0}", "1e80", None, "q",
        lambda x, k=F(1e-318), n=F(4): x / (1 / k + x ** n) ** (1 / n))
    # q K is subnormal and K x < 1, which exercises the logistic for negative arguments.
    add("KhanSlopeSubnormalScale", "m::Khan{1e-300, 1e-10, 0.65}", "1e9", None, "d",
        lambda x, q=F(1e-300), k=F(1e-10), n=F(0.65): q * k * (1 + (1 - n) * k * x) / (1 + k * x) ** (n + 1))
    kp = [F(0.81465098076325748), F(1.1647763374114983), F(0.65260031599841839)]
    khan = lambda x: kp[0] * kp[1] * (1 + (1 - kp[2]) * kp[1] * x) / (1 + kp[1] * x) ** (kp[2] + 1)
    add("KhanSlopeOverflow", "m::Khan{0.81465098076325748, 1.1647763374114983, 0.65260031599841839}",
        "1.3337832028376629e190", None, "d", khan)
    add("RadkePrausnitsISlopeOverflow", "m::RadkePrausnitsI{0.81465098076325748, 1.1647763374114983, 0.65260031599841839}",
        "1.3337832028376629e190", None, "d", khan)
    hp = [F(11.722096162784858), F(0.46340614339292169), F(4.9891706163276739)]
    add("HillUptakeOverflow", "m::Hill{11.722096162784858, 0.46340614339292169, 4.9891706163276739}",
        "7.8407160331927014e132", None, "q", lambda x: hp[0] * x ** hp[2] / (hp[1] + x ** hp[2]))
    add("HillSlopeOverflow", "m::Hill{11.722096162784858, 0.46340614339292169, 4.9891706163276739}",
        "1e40", None, "d", lambda x: hp[0] * hp[2] * hp[1] * x ** (hp[2] - 1) / (hp[1] + x ** hp[2]) ** 2)
    add("SipsUptakeOverflow", "m::Sips{1.0, 1.0, 0.001}", "3.0", None, "q", lambda x: x ** 1000 / (1 + x ** 1000))
    add("SipsSlopeOverflow", "m::Sips{1.0, 1.0, 0.001}", "1.5", None, "d",
        lambda x: x ** 1000 / (mpf("0.001") * x * (1 + x ** 1000) ** 2))
    add("UnilanSubnormalHeterogeneity", "m::Unilan{1.0, 1.0, 1e-310}", "1.0", None, "q", lambda x: x / (1 + x))
    add("VirialBracketOverflow", "m::Virial{1e200, 1.0, 0.0, 0.0}", "1e110", None, "q",
        lambda x: lambertw(F(1e200) * x).real)
    cp = [F(9.122305628560941), F(0.77459588353049758), F(7.1288026933888089)]
    add("KobleCorriganUptakeOverflow", "m::KobleCorrigan{9.122305628560941, 0.77459588353049758, 7.1288026933888089}",
        "4.0572204770543128e171", None, "q", lambda x: cp[0] * x ** cp[2] / (1 + cp[1] * x ** cp[2]))
    add("HollKrichUptakeOverflow", "m::HollKrich{3.0, 1.0, 1.3}", "1e300", None, "q",
        lambda x: 3 * x ** mpf("1.3") / (1 + x ** mpf("1.3")))
    add("LangmuirFreundlichSlopeOverflow", "m::LangmuirFreundlich{3.0, 1.0, 1.3}", "1e120", None, "d",
        lambda x: 3 * mpf("1.3") * x ** mpf("0.3") / (1 + x ** mpf("1.3")) ** 2)
    qp = [F(0.75319238719504578), F(0.19828366191927566), F(0.16569033909244538)]
    add("QuadraticUptakeOverflow", "m::Quadratic{0.75319238719504578, 0.19828366191927566, 0.16569033909244538}",
        "9.0623362154634438e194", None, "q", lambda x: qp[0] * x * (qp[1] + 2 * qp[2] * x) / (1 + qp[1] * x + qp[2] * x * x))
    add("QuadraticSlopeOverflow", "m::Quadratic{0.75319238719504578, 0.19828366191927566, 0.16569033909244538}",
        "1e100", None, "d", lambda x: qp[0] * (qp[1] + 4 * qp[2] * x + qp[1] * qp[2] * x * x) / (1 + qp[1] * x + qp[2] * x * x) ** 2)
    op = [F(14.455039649766984), F(2.1813839062707685), F(0.83787514184186629)]
    add("OBrienMyersUptakeOverflow", "m::OBrienMyers{14.455039649766984, 2.1813839062707685, 0.83787514184186629}",
        "4.3712238423945574e252", None, "q",
        lambda x: op[0] * (op[1] * x / (1 + op[1] * x) + op[2] ** 2 * op[1] * x * (1 - op[1] * x) / (2 * (1 + op[1] * x) ** 3)))
    jp = [F(7450.3461810206272), F(4.0308408527294852e-05), F(2313.5441548880053), F(68938.09664470244)]
    add("JensenSeatonUptakeOverflow",
        "m::JensenSeaton{7450.3461810206272, 4.0308408527294852e-05, 2313.5441548880053, 68938.09664470244}",
        "5648.4654762438367", None, "q",
        lambda x: jp[0] * x * (1 + (jp[0] * x / (jp[1] * (1 + jp[2] * x))) ** jp[3]) ** (-1 / jp[3]))
    add("DualSiteLangmuirSlopeOverflow", "m::DualSiteLangmuir{2e20, 0.85, 1.5, 0.15}", "1e160", None, "d",
        lambda x: F(2e20) * F(0.85) / (1 + F(0.85) * x) ** 2 + F(1.5) * F(0.15) / (1 + F(0.15) * x) ** 2)
    add("RedlichPetersonSlopeOverflow", "m::RedlichPeterson{5.0, 0.65, 0.85}", "1e300", None, "d",
        lambda x: 5 * (1 + (1 - F(0.85)) * F(0.65) * x ** F(0.85)) / (1 + F(0.65) * x ** F(0.85)) ** 2)
    add("FowlerGuggenheimSlopeOverflow", "m::FowlerGuggenheim{1e20, 1e-10, 900.0}", "1e160", "300.0", "d",
        lambda x, a=F(1e20), K=F(1e-10), W=F(900), T=F(300):
        implicit_slope(lambda s: s - log(K) + W * lg(s) / (R * T), lambda s: a * lg(s), x))
    add("KiselevSlopeOverflow", "m::Kiselev{1e20, 1e-10, 0.6}", "1e160", None, "d",
        lambda x, a=F(1e20), K=F(1e-10), n=F(0.6):
        implicit_slope(lambda s: s - log(K) - log(1 + n * lg(s)), lambda s: a * lg(s), x))
    return out


rows = []
for name, ctor, arg, temp, qty, fun in cases():
    value = fun(F(arg))
    rows.append(f'    {{"{name}", [] {{ return {ctor}; }}, {arg}, {temp or "0.0"}, {"true" if temp else "false"}, '
                f'{"true" if qty == "d" else "false"}, {mp.nstr(value, 20, min_fixed=0, max_fixed=0)}}},')

header = f"""//==============================================================================
// Name        : scale_cases.inc
// Authors     : Joao Flavio Vasconcellos
// Description : References for arguments whose intermediates leave the double range.
//
// Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
// Licence     : MIT License (see LICENSE.txt)
// SPDX-License-Identifier: MIT
//==============================================================================

// Generated by tools/verification/scale_cases.py (400-digit mpmath); do not edit.
#pragma once
"""
(ROOT / "IsothermTest/Core/ScaleRobustness/scale_cases.inc").write_text(
    header.replace("#pragma once\n", "") + "\n".join(rows) + "\n", encoding="utf-8")
print(f"{len(rows)} cases written")
