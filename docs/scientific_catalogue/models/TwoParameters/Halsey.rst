..
   ==============================================================================
   Name        : Halsey.rst
   Authors     : Joao Flavio Vasconcellos
   Version     : 2.1.0
   Description : Halsey scientific documentation and numerical parameter sensitivities.

   Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
   Licence     : MIT License (see LICENSE.txt)
   SPDX-License-Identifier: MIT
   ==============================================================================

Halsey isotherm
===============

Original publication and scope
------------------------------

Halsey, G., and Taylor, H. S. (1947), *The Adsorption of Hydrogen on
Tungsten Powders*, *The Journal of Chemical Physics*, **15** (9), 624–630.
DOI: `10.1063/1.1746618 <https://doi.org/10.1063/1.1746618>`_.
This experimental study preceded Halsey's treatment of adsorption on
non-uniform surfaces.

Halsey, G. (1948), *Physical Adsorption on Non-Uniform Surfaces*,
*The Journal of Chemical Physics*, **16** (10), 931–937.
DOI: `10.1063/1.1746689 <https://doi.org/10.1063/1.1746689>`_.
The original multilayer relation is expressed through relative gas pressure
:math:`p/p_0` and surface coverage :math:`\theta`, in the form
:math:`\ln(p/p_0)=-a/\theta^r`. It is not a reciprocal-concentration law.

The related historical framework includes Frenkel, J., *Kinetic Theory of
Liquids* (Clarendon Press, 1946), and Hill, T. L. (1952), *Theory of Physical
Adsorption*, *Advances in Catalysis*, **4**, 211–258.
DOI: `10.1016/S0360-0564(08)60615-X <https://doi.org/10.1016/S0360-0564(08)60615-X>`_.
These works are commonly cited in connection with the
Frenkel–Halsey–Hill (FHH) treatment of multilayer adsorption.

Chu, K. H., Bashiri, H., Hashim, M. A., Abd Shukor, M. Y., and Bollinger,
J.-C. (2023), *The Halsey isotherm for water contaminant adsorption is fake*,
*Separation and Purification Technology*, **313**, 123500.
DOI: `10.1016/j.seppur.2023.123500 <https://doi.org/10.1016/j.seppur.2023.123500>`_.
The authors distinguish the original gas-adsorption isotherm from a
frequently used liquid-phase power-law form, which they show to be
mathematically equivalent to a reparameterised Freundlich relation.
Their terminology refers to that specific liquid-phase formulation;
it should not be treated as a replacement for comparing actual equations.

Version 2.1.0 implements the original relation. Solving
:math:`\ln x=-a/\theta^r` for the uptake and writing :math:`A=a\,q_m^{\,r}`,
:math:`n=r` gives the form below, in which :math:`x=p/p_0`. Earlier versions
implemented the reciprocal-concentration law :math:`q_e=(K_H/C_e)^{1/n}`,
which decreases with concentration and is not an adsorption isotherm in the
usual sense; it is no longer provided.

Mathematical formulation
------------------------

.. math::

   q=\left(\frac{A}{-\ln x}\right)^{1/n},\qquad x=\frac{p}{p_0}.

The admissible parameter and input domain is

.. math::

   A>0,\quad n>0,\quad 0\leq x<1.

The uptake increases from :math:`q=0` at :math:`x=0` and diverges as
:math:`x\to1^-`. The derivative,

.. math::

   \frac{\mathrm{d}q}{\mathrm{d}x}=\frac{q}{n\,x\,(-\ln x)},

is positive for :math:`0<x<1` and unbounded as :math:`x\to0^+`, so the
derivative is not evaluated at :math:`x=0`. The equation is the special case
:math:`C_s=1`, :math:`q_m=A^{1/n}`, :math:`s=n` of
:doc:`../ThreeParameters/FrenkelHalseyHill`; the test suite checks this
identity.

The adjustable parameters are :math:`A`, :math:`n`.

C++20 usage
-----------

.. code-block:: cpp

   #include <isotherm/isotherm.hpp>

   const isotherm::models::Halsey model{3.0, 2.3};
   const isotherm::Real uptake = isotherm::evaluate(model, 0.5);   // 1.8908207
   const isotherm::Real slope = isotherm::derivative(model, 0.5);  // 2.3720675

.. raw:: html

   <div class="isotherm-source-tools" role="navigation" aria-label="Halsey source code">
     <a class="isotherm-source-action" href="../../../source-browser/src/isotherm/models/TwoParameters/Halsey.hpp.html">Implementation</a>
     <a class="isotherm-source-action" href="../../../source-browser/IsothermTest/TwoParameters/Halsey/test_halsey.cpp.html">Tests</a>
     <a class="isotherm-source-action" href="../../../source-browser/Examples/TwoParameters/Halsey/main.cpp.html">Example</a>
   </div>

Halsey isotherm plot
--------------------

.. figure:: ../../../_static/figures/halsey_curve.svg
   :width: 95%
   :alt: Equilibrium uptake computed by the compiled Halsey C++ example.

   Halsey uptake for :math:`A=3.0`, :math:`n=2.3`.

Derivative
----------

.. figure:: ../../../_static/figures/halsey_derivative.svg
   :width: 95%
   :alt: Derivative with respect to relative pressure, obtained from the compiled C++ model.

   Derivative of Halsey uptake for :math:`A=3.0`, :math:`n=2.3`.

Numerical sensitivity
---------------------

For each parameter :math:`k_i`, the scaled parameter sensitivity is

.. math::

   \lambda_i(x)=k_i\frac{\partial q(x)}{\partial k_i}.

Numerical values are obtained by perturbing individual parameters and evaluating new instances of the C++ model. The accompanying C++20 example performs this procedure.

.. figure:: ../../../_static/figures/halsey_sensitivity.svg
   :width: 95%
   :alt: Numerical scaled sensitivities of both Halsey parameters in one plot.

   Scaled sensitivities :math:`\lambda_{A}`, :math:`\lambda_{n}` versus relative
   pressure.

Validation and limitations
--------------------------

.. math::

   A>0,\quad n>0,\quad 0\leq x<1.
