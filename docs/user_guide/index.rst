..
   ==============================================================================
   Name        : index.rst
   Authors     : Joao Flavio Vasconcellos
   Version     : 2.1.0
   Description : User installation and C++ integration guide.

   Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
   Licence     : MIT License (see LICENSE.txt)
   SPDX-License-Identifier: MIT
   ==============================================================================

User guide
==========

Installing the C++20 interface
-------------------------------------------

.. code-block:: console

   cmake -S . -B build/release -DISOTHERM_BUILD_TESTS=OFF
   cmake --build build/release
   cmake --install build/release --prefix install

A consuming CMake application uses ``find_package(IsothermPP CONFIG REQUIRED)``
and links ``Isotherm::Isotherm``. The stable public header is
``isotherm/isotherm.hpp``.

The first implemented scientific models are ``isotherm::models::Henry`` and
``isotherm::models::Langmuir``. See the scientific catalogue for a mathematical
reference and the accompanying runnable examples. The independent GoogleTest
suites verify the principal identities and domains of both models.


Derivative at zero concentration
--------------------------------

Transport calculations often start from a clean adsorbent, so the derivative
is frequently requested at :math:`x=0`. Every model applies the same rule:
``derivative(model, 0)`` returns the right derivative when it is finite and
throws ``isotherm_error`` with ``error_code::outside_domain`` when it is
unbounded, so that a real singularity is never replaced by a number. For
Langmuir-type models the finite value is the Henry slope; for uptakes that
behave as :math:`c\,x^e` near zero it is 0 for :math:`e>1` and :math:`c` for
:math:`e=1`.

The derivative is unbounded at zero, and therefore rejected, for Freundlich
with :math:`n>1`, Halsey, Harkins–Jura, Frenkel–Halsey–Hill and MacMillan–Teller,
and for power-law forms whose exponent at low concentration is below one
(Sips, Hill, Langmuir–Freundlich, Holl–Krich, Koble–Corrigan,
Brouers–Sotolongo, Baudu, Fritz–Schlünder IV and V, Marczewski–Jaroniec with
:math:`K_3<1`, Oswin with :math:`C+DT>1` and Weber–Van Vliet with :math:`K_4>1`).
Temkin is not defined at zero, and Henderson and Smith take temperature as the
independent variable. The test suite checks each finite value against the
limit of :math:`q(x)/x`.

Building the manuals
--------------------

Activate the WSL virtual environment where you installed Sphinx and run:

.. code-block:: console

   python -m sphinx --version
   cmake -S . -B build -DISOTHERM_BUILD_DOCS=ON \
     -DISOTHERM_SPHINX_PYTHON="$(command -v python)"
   cmake --build build --target docs-check
   cmake --build build --target docs-html
   cmake --build build --target docs-pdf

PDF generation uses HTML/CSS and WeasyPrint; both formats share the same RST pages.
