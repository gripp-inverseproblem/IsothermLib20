..
   ==============================================================================
   Name        : index.rst
   Authors     : Joao Flavio Vasconcellos
   Description : Isotherm++ 2.0 project source and documentation.
   
   Copyright   : Copyright (C) 2026 Joao Flavio Vasconcellos
   Licence     : MIT License (see LICENSE.txt)
   SPDX-License-Identifier: MIT
   ==============================================================================

C++20 architecture
==================

Core principles
---------------

The library is header-only and never uses inheritance or virtual functions in
its model architecture. A scientific model is a value type whose constructor
validates the parameters and whose member functions ``evaluate`` and
``derivative`` return the adsorbed amount and its derivative with respect to
the independent variable. Each model has an ``isotherm::model_traits``
specialisation that gives the number and names of its parameters, its
independent variable, whether the equation is explicit or implicit and whether
the model depends on temperature.

``scalar_isotherm``, ``thermal_isotherm``, their ``differentiable_`` variants
and ``parameterised_model`` are compile-time concepts. The core provides the
free functions ``evaluate``, ``derivative`` and ``evaluate_into``, which
validate the independent variable and reject non-finite results, and
``parameters``, ``parameter``, ``with_parameter`` and ``with_parameters``,
which read parameters or return a new, validated model with replaced values.
Individual model implementations remain responsible for their physical domain
and parameter restrictions.

The signature concepts do not distinguish a concentration from a relative
pressure, a water activity or a temperature. ``isotherm_in<Model, V>`` and its
shorthand ``concentration_isotherm<Model>`` add that condition from
``model_traits<Model>::variable``, so a solver that adds
:math:`\mathrm{d}q/\mathrm{d}C` to a storage term can reject, at compile time,
a model whose independent variable is temperature:

.. code-block:: cpp

   template<class Model>
       requires isotherm::differentiable_scalar_isotherm<Model> &&
                isotherm::concentration_isotherm<Model>
   isotherm::Real capacity(const Model& m, isotherm::Real c,
                           isotherm::Real eps, isotherm::Real rho) {
       return eps + rho * isotherm::derivative(m, c);
   }

The concepts check the kind of variable, not its units, which remain the
responsibility of the caller.

Derivatives and implicit models
-------------------------------

Every model returns the derivative from its exact expression. Implicit models
compute the adsorbed amount numerically, in most cases by bisection on an
interval that contains the root, to the resolution of double precision; the
derivative then follows from implicit differentiation at that value.

Numerical policy
----------------

A formula that is correct in exact arithmetic can fail in double precision
when an intermediate leaves the representable range while the result does not:
:math:`x^n` can overflow in the denominator of a saturating isotherm, or a
product such as :math:`KC` can underflow before it is multiplied by a large
capacity. Each model therefore evaluates its formula as written, which is the
most accurate route for ordinary arguments, and accepts the result when it and
the intermediates that can leave the range are normal numbers. Otherwise it
falls back to an equivalent expression in logarithms, built from the helpers
in ``isotherm/core/numerics.hpp``: a softplus :math:`\ln(1+e^z)`, a logistic
function evaluated on the side where the exponential cannot overflow, and
:math:`\ln(e^a+e^b)`. The fallback loses about :math:`|\ln y|` units in the last
place of a result :math:`y`, so it is used only where the direct formula has
already failed. A result is zero only where the exact value is below the
smallest subnormal number. The test programme ``ScaleRobustness`` holds
arguments of this kind with 400-digit references from
``tools/verification/scale_cases.py``.

The validation relies on ``std::isfinite`` and ``std::isnan``. The library
must not be compiled with ``-ffast-math`` or ``-ffinite-math-only``, which let
the compiler remove those checks; ``isotherm/core/type.hpp`` stops the
compilation with an error when either option is detected.

Data and units
--------------

The scalar independent variable must be interpreted using the model's
scientific metadata: concentration, pressure, relative pressure or, for some
moisture-sorption sections, temperature. The library does not impose a
dimensional-analysis system. Temperature-dependent models accept an absolute
temperature in kelvin as an additional argument.

Error handling
--------------

Errors are raised as ``isotherm_error`` exceptions with explicit codes.
No library operation calls ``exit`` or terminates the host application. The
free function ``parameters`` is ``noexcept`` only when the model's own
``parameters`` member is, so a user-defined model that throws there does not
terminate the program.

The free functions ``evaluate`` and ``derivative`` reject a non-finite result;
the member functions of the models do not, and may return NaN or infinity
where the exact result lies outside the double range. ``evaluate_into``
requires its input and output spans not to overlap partially; identical spans
are allowed.
Bulk evaluations write incrementally and do not provide rollback if a
later point fails.

Current scope
-------------

The library covers single-component equilibrium. It does not include a
parameter-fitting module; parameters are estimated with an optimiser chosen by
the user, through the parameter functions described above.
