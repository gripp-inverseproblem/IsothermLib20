..
   ==============================================================================
   Name        : RadkePrausnitsIII.rst
   Authors     : Joao Flavio Vasconcellos
   Version     : 2.1.0
   Description : Model equation, validity, code example and reproducible figures.

   Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
   Licence     : MIT License (see LICENSE.txt)
   SPDX-License-Identifier: MIT
   ==============================================================================

Radke–Prausnitz III isotherm
============================

Original publication and scope
------------------------------

The original adsorption study is Radke and Prausnitz (1972),
*Adsorption of Organic Solutes from Dilute Aqueous Solution of Activated
Carbon*, *Industrial & Engineering Chemistry Fundamentals*, **11** (4),
445–451 (`DOI <https://doi.org/10.1021/i160044a003>`_). It concerns
the equilibrium adsorption of organic solutes from dilute aqueous
solutions onto activated carbon. The three expressions labelled I, II
and III in this catalogue are specific mathematical parametrisations;
their common historical attribution does not establish that they are
interchangeable.

Tran, Bollinger, Salvestrini, Chu and Juang (2023), *Critical Review and
Discussion of the Nonlinear Form of Radke–Prausnitz Model in Adsorption
Solid–Liquid Phases*, *Journal of Environmental Engineering*, **149** (3),
03122006 (`DOI: 10.1061/JOEEDU.EEENG-7074
<https://doi.org/10.1061/JOEEDU.EEENG-7074>`_), examine the nonlinear
expression, parameter dimensions and correct attribution to Radke and
Prausnitz (1972). In particular, their analysis specifies the admissible
exponent range for the correctly parametrised Radke–Prausnitz expression.

Tran, Bollinger, Lima and Juang (2023), *How to avoid mistakes in treating
adsorption isotherm data (liquid and solid phases): Some comments about
correctly using Radke-Prausnitz nonlinear model and Langmuir equilibrium
constant*, *Journal of Environmental Management*, **325** (Part A), 116475
(`DOI: 10.1016/j.jenvman.2022.116475
<https://doi.org/10.1016/j.jenvman.2022.116475>`_), identify incorrect
nonlinear forms and errors in the dimensional interpretation of adsorption
equilibrium constants.

The implemented form III is
:math:`q_e=AKC_e^n/(1+KC_e^{n-1})`. For :math:`0<n<1`, its
low-concentration limit is :math:`q_e\sim AC_e` (Henry law),
whereas the high-concentration limit is
:math:`q_e\sim AKC_e^n` (Freundlich-type growth). At
:math:`n=1` it is linear, not Langmuir; the Langmuir expression arises
in the limiting case :math:`n\to0` at positive concentration, after
identifying the corresponding saturation capacity and affinity.
The C++ class follows Tran et al. (2023) and accepts :math:`0\leq n\leq 1`.
With :math:`n=0` the equation is a Langmuir isotherm and with :math:`n=1` it is
linear. For :math:`n>1` the Henry and Freundlich limits at low and high
concentration would be interchanged, and such exponents are rejected. The
derivative at :math:`C_e=0` is :math:`A` for :math:`n<1` and :math:`AK/(1+K)`
for :math:`n=1`.

The algebraically equivalent alternative
:math:`q_e=A B C_e^\beta/(A+B C_e^{\beta-1})` uses
the same :math:`A`, with :math:`K=B/A` and :math:`n=\beta`. :math:`A` is the
Henry coefficient of the dilute limit, not a saturation capacity, which is
why the parameter is named ``A`` rather than ``q_max``. For dimensional
concentration, consistency of the implemented expression requires
:math:`[K]=[C_e]^{1-n}` and :math:`[A]=[q_e]/[C_e]`.


Mathematical formulation
------------------------

.. math::

   q_e=\frac{AKc_e^n}{1+Kc_e^{n-1}}

The three adjustable parameters are ``A``, ``K`` and ``n``.
All must be strictly positive and finite. The model accepts finite,
non-negative equilibrium concentrations, while the derivative requires
strictly positive concentration.

An analytical concentration derivative is implemented and checked against an
independently calculated centred difference.

The implementation requires the following admissible parameter and input domain:

.. math::

   A>0,\quad K>0,\quad 0\leq n\leq1,\quad C_e\geq0.

C++20 usage
-----------

.. code-block:: cpp

   #include <isotherm/isotherm.hpp>

   const isotherm::models::RadkePrausnitsIII model{5, 0.65, 0.7};
   const isotherm::Real uptake = isotherm::evaluate(model, 0.8);   // 1.6401215
   const isotherm::Real slope = isotherm::derivative(model, 0.8);  // 1.6872936

.. raw:: html

   <div class="isotherm-source-tools" role="navigation" aria-label="RadkePrausnitsIII source code">
     <a class="isotherm-source-action" href="../../../source-browser/src/isotherm/models/ThreeParameters/RadkePrausnitsIII.hpp.html">Implementation</a>
     <a class="isotherm-source-action" href="../../../source-browser/IsothermTest/ThreeParameters/RadkePrausnitsIII/test_radke_prausnits_i_i_i.cpp.html">Tests</a>
     <a class="isotherm-source-action" href="../../../source-browser/Examples/ThreeParameters/RadkePrausnitsIII/main.cpp.html">Example</a>
   </div>

RadkePrausnitsIII isotherm plot
-------------------------------

.. figure:: ../../../_static/figures/radke_prausnits_i_i_i_curve.svg
   :width: 95%
   :alt: Uptake curve computed with the compiled C++20 RadkePrausnitsIII implementation.

   Radke–Prausnitz III uptake for :math:`A=5`, :math:`K=0.65`, :math:`n=0.7`.

Concentration derivative
------------------------

.. figure:: ../../../_static/figures/radke_prausnits_i_i_i_derivative.svg
   :width: 95%
   :alt: Analytical slope from the compiled C++20 RadkePrausnitsIII model.

   Concentration derivative of Radke–Prausnitz III uptake for :math:`A=5`,
   :math:`K=0.65`, :math:`n=0.7`.

Numerical sensitivity
---------------------

For each coefficient :math:`k_i`, the numerical scaled sensitivity is

.. math::

   \lambda_i(C_e)=k_i\frac{\partial q_e}{\partial k_i}.

Numerical values are obtained by perturbing individual parameters and evaluating new instances of the C++ model. The accompanying C++20 example performs this procedure.

.. figure:: ../../../_static/figures/radke_prausnits_i_i_i_sensitivity.svg
   :width: 95%
   :alt: Comparative numerical parameter sensitivities for the RadkePrausnitsIII model.

   Scaled sensitivities :math:`\lambda_{A}`, :math:`\lambda_{K}`, :math:`\lambda_{n}`
   versus equilibrium concentration.

Validation and limitations
--------------------------

.. math::

   A>0,\quad K>0,\quad 0\leq n\leq1,\quad C_e\geq0.
