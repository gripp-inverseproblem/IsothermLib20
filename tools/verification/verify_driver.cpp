//==============================================================================
// Name        : verify_driver.cpp
// Authors     : Joao Flavio Vasconcellos
// Version     : 2.1.0
// Description : Prints library uptake and derivative for the verification grids.
//
// Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
// Licence     : MIT License (see LICENSE.txt)
// SPDX-License-Identifier: MIT
//==============================================================================

// Verification driver: reads "Model T x1 x2 ..." lines on stdin and prints,
// for every point, the library uptake and analytical derivative with 17
// significant digits. Errors raised by the library are reported, not hidden.
#include <cstdio>
#include <functional>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include "isotherm/isotherm.hpp"

using isotherm::Real;
namespace m = isotherm::models;

struct Entry {
    std::function<Real(Real, Real)> q;
    std::function<Real(Real, Real)> d;
};

template<class M> Entry scalar(M model) {
    return {[model](Real x, Real) { return isotherm::evaluate(model, x); },
            [model](Real x, Real) { return isotherm::derivative(model, x); }};
}
template<class M> Entry thermal(M model) {
    return {[model](Real x, Real t) { return isotherm::evaluate(model, x, t); },
            [model](Real x, Real t) { return isotherm::derivative(model, x, t); }};
}

int main() {
    std::map<std::string, Entry> r;
    r["Henry"] = scalar(m::Henry{1.25});
    r["AntiLangmuir"] = scalar(m::AntiLangmuir{1.6, 0.12});
    r["DubininRadushkevich"] = thermal(m::DubininRadushkevich{2.7, 1e-6});
    r["DubininRadushkevichLiquid"] = thermal(m::DubininRadushkevichLiquid{2.7, 1e-6});
    r["Elovich"] = scalar(m::Elovich{2.4, 0.8});
    r["Freundlich"] = scalar(m::Freundlich{1.4, 2.0});
    r["Halsey"] = scalar(m::Halsey{3.0, 2.3});
    r["HarkinJura"] = scalar(m::HarkinJura{1.7, 1.2});
    r["Jovanovic"] = scalar(m::Jovanovic{2.5, 0.35});
    r["Langmuir"] = scalar(m::Langmuir{1.87902, 0.698076});
    r["Temkin"] = thermal(m::Temkin{4.0, 1800.0});
    r["Volmer"] = scalar(m::Volmer{4.5, 0.7});
    r["Aranovich"] = scalar(m::Aranovich{3.5, 0.8, 0.5});
    r["BingelWalton"] = scalar(m::BingelWalton{4, 0.35, 0.8});
    r["BingelWaltonNegativeB"] = scalar(m::BingelWalton{4, 0.35, -0.2});
    r["MarczewskiJaroniecToth"] = scalar(m::MarczewskiJaroniec{5, 0.65, 0.6, 1.0});
    r["RadkePrausnitsIIILangmuir"] = scalar(m::RadkePrausnitsIII{5, 0.65, 0.0});
    r["BrouersSotolongo"] = scalar(m::BrouersSotolongo{5, 0.65, 1.3});
    r["BrunauerEmmettTeller"] = scalar(m::BrunauerEmmettTeller{5, 2, 8});
    r["DubininAstakhov"] = scalar(m::DubininAstakhov{4.8, 0.3, 2});
    r["FloryHuggins"] = scalar(m::FloryHuggins{4.2, 0.55, 1.4});
    r["FloryHugginsVST"] = scalar(m::FloryHugginsVST{4.2, 1.3, 0.35});
    r["FowlerGuggenheim"] = thermal(m::FowlerGuggenheim{5, 0.8, 900});
    r["FrenkelHalseyHill"] = scalar(m::FrenkelHalseyHill{2.4, 1.2, 2.5});
    r["FritzSchlunder"] = scalar(m::FritzSchlunder{0.9, 0.65, 0.85});
    r["Frumkin"] = scalar(m::Frumkin{4.1, 0.7, 1});
    r["GAB"] = scalar(m::GAB{3.4, 1.8, 0.72});
    r["Henderson"] = scalar(m::Henderson{0.015, 1.7, 0.65});
    r["Hill"] = scalar(m::Hill{5, 1.2, 1.4});
    r["HillDeBoer"] = thermal(m::HillDeBoer{5, 0.8, 900});
    r["HollKrich"] = scalar(m::HollKrich{5, 0.65, 1.3});
    r["Jossens"] = scalar(m::Jossens{5, 0.65, 1.15});
    r["Khan"] = scalar(m::Khan{5, 0.65, 0.85});
    r["Kiselev"] = scalar(m::Kiselev{5, 0.8, 0.6});
    r["FrumkinRepulsive"] = scalar(m::Frumkin{4.1, 0.7, -1.5});
    r["FowlerGuggenheimAttractive"] = thermal(m::FowlerGuggenheim{5, 0.8, -6000});
    r["HillDeBoerStrong"] = thermal(m::HillDeBoer{5, 0.8, 14000});
    r["KiselevNoAssociation"] = scalar(m::Kiselev{5, 0.8, 0});
    r["FloryHugginsVSTNegativeAlpha"] = scalar(m::FloryHugginsVST{4.2, 1.3, -0.5});
    r["VirialSigned"] = scalar(m::Virial{1, -0.3, 0.05, 0.01});
    r["KobleCorrigan"] = scalar(m::KobleCorrigan{5, 0.65, 1.3});
    r["LangmuirFreundlich"] = scalar(m::LangmuirFreundlich{5, 0.65, 1.3});
    r["MacMillanTeller"] = scalar(m::MacMillanTeller{5, 0.7, 8});
    r["OBrienMyers"] = scalar(m::OBrienMyers{4.5, 0.7, 0.5});
    r["Quadratic"] = scalar(m::Quadratic{4, 0.8, 0.16});
    r["RadkePrausnitsI"] = scalar(m::RadkePrausnitsI{5, 0.65, 0.85});
    r["RadkePrausnitsII"] = scalar(m::RadkePrausnitsII{5, 0.65, 0.85});
    r["RadkePrausnitsIII"] = scalar(m::RadkePrausnitsIII{5, 0.65, 0.7});
    r["RedlichPeterson"] = scalar(m::RedlichPeterson{5, 0.65, 0.85});
    r["Sips"] = scalar(m::Sips{5, 0.65, 1.3});
    r["Toth"] = scalar(m::Toth{5, 0.65, 1.3});
    r["Unilan"] = scalar(m::Unilan{5, 0.65, 0.7});
    r["ValenzuelaMyers"] = scalar(m::ValenzuelaMyers{5, 0.65, 0.7});
    r["ViethSladek"] = scalar(m::ViethSladek{5, 0.65, 0.2});
    r["Baudu"] = scalar(m::Baudu{1.95325, 0.513664, 0.0435246, 0.00605498});
    r["DualSiteLangmuir"] = scalar(m::DualSiteLangmuir{2.5, 0.85, 1.5, 0.15});
    r["FritzSchlunderIV"] = scalar(m::FritzSchlunderIV{71.3166, 0.357335, 0.779255, 0.669959});
    r["JensenSeaton"] = scalar(m::JensenSeaton{1.4, 3, 0.18, 1.4});
    r["MarczewskiJaroniec"] = scalar(m::MarczewskiJaroniec{4.99159, 0.240965, 0.0686414, 0.0818727});
    r["Oswin"] = thermal(m::Oswin{2.0, -0.002, 1.7, 0.001});
    r["Smith"] = scalar(m::Smith{1.4, -0.001, 0.55, 0.5});
    r["Virial"] = scalar(m::Virial{1, 0.25, 0.045, 0.01});
    r["WeberVanVliet"] = scalar(m::WeberVanVliet{0.087093, 3.19814, 0.0647897, 0.769393});
    r["WilsonVST"] = scalar(m::WilsonVST{4, 1.2, 0.9, 1.1});
    r["FritzSchlunderV"] = scalar(m::FritzSchlunderV{6.05758, 0.217337, 0.0885359, 0.0746286, 0.0169304});
    r["TripleSiteLangmuir"] = scalar(m::TripleSiteLangmuir{1.5, 0.9, 2.1, 0.3, 0.7, 0.08});

    std::string line;
    while (std::getline(std::cin, line)) {
        std::istringstream in(line);
        std::string name; Real t; in >> name >> t;
        auto it = r.find(name);
        if (it == r.end()) { std::printf("%s MISSING\n", name.c_str()); continue; }
        std::string tok;
        while (in >> tok) {
            const Real x = std::stod(tok);
            std::printf("%s %s ", name.c_str(), tok.c_str());
            try { std::printf("%.17g ", it->second.q(x, t)); }
            catch (const isotherm::isotherm_error& e) { std::printf("ERR "); }
            try { std::printf("%.17g\n", it->second.d(x, t)); }
            catch (const isotherm::isotherm_error& e) { std::printf("ERR\n"); }
        }
    }
    std::fprintf(stderr, "%zu models registered\n", r.size());
}
