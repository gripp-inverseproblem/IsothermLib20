..
   ==============================================================================
   Name        : index.rst
   Authors     : Joao Flavio Vasconcellos
   Version     : 2.1.0
   Description : Scope and evidence of current software tests.

   Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
   Licence     : MIT License (see LICENSE.txt)
   SPDX-License-Identifier: MIT
   ==============================================================================

Verification and validation
===========================

The CTest suite combines a GoogleTest test file for every model, smoke
programmes that check reference values without GoogleTest, tests of the
parameter interface and of the declared algebraic equivalences, residual
checks of the implicit equations, and checks of the documentation sources.
It is run with ``cmake --build build --target run_all_tests``. The library
compiles without warnings under GCC 13 and Clang 18 with ``-Wall -Wextra
-Wpedantic``, and the test suite runs cleanly under AddressSanitizer and
UndefinedBehaviorSanitizer.

Two parts of the suite apply to every model.

``Core/ReferenceValues`` compares the uptake and its derivative with reference
values computed in 160-digit arithmetic with mpmath, at concentrations from
:math:`10^{-20}` to :math:`10^{6}` (or across bounded domains up to 99.9% of the
bound), with a relative tolerance of :math:`10^{-12}`. The parameter sets include
cases that only the admissible domains of version 2.1.0 contain, such as a
repulsive Frumkin, an attractive Fowler–Guggenheim and a virial expansion with
a negative first coefficient. The reference equations are transcribed from this
manual, not from the C++ source, so the comparison detects errors in coding the
documented relation and losses of accuracy in double precision. It cannot
detect an error in the documented relation itself, because the reference would
reproduce it. The scripts in ``tools/verification`` regenerate the reference
values.

``Core/ModelProperties`` does not depend on any transcription of the equations.
For every catalogued parameter set it checks, on a grid of 4000 points, that
the uptake is finite, non-negative and increasing and that its derivative is
non-negative. It also checks identities between models at limiting parameter
values (for example, Frumkin with :math:`g=0`, Kiselev with :math:`a=0` and
Fowler–Guggenheim with :math:`W=0` against Langmuir, Bingel–Walton with
:math:`b=0` against Jovanovic, Dubinin–Astakhov with :math:`n=2` against
Dubinin–Radushkevich, and Halsey against Frenkel–Halsey–Hill), and the
boundaries of the admissible parameter domains. These checks detect errors that
a reference computed from the same specification would repeat, such as a
decreasing isotherm or two models that should coincide and do not.

Fidelity to the original publications rests on the literature review recorded
on each model page; where an implemented form differs from a published one, the
difference is stated there. The tests verify the implementation of the stated
equations; they are not a substitute for experimental validation.

The documentation target ``docs-figures`` regenerates the model plots from the
compiled C++20 examples rather than from independent Python model equations.
``docs-html`` builds the HTML manual with Sphinx, and ``docs-pdf`` renders the
A4 PDF from HTML and CSS with WeasyPrint, redrawing each model's plots from the
same example data.
