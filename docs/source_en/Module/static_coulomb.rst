.. include:: common_OPTs.rst_


static_coulomb
========================

Compute Coulomb stress changes from projected normal and shear stresses


Synopsis
--------

**grt static coulomb**
|-G|\ *ingrid*
|-F|\ *friction*
[ **-h** ]


Description
-----------

The :doc:`static_coulomb` module reads **sigma_n** and **tau_s** from the input static synthesis
file
and computes the Coulomb stress change at each receiver using:

.. math::

    \Delta CFS = \Delta \tau_\text{s} + \mu^{'} \times \Delta \sigma_\text{n}

where **friction** is the dimensionless effective friction coefficient. **sigma_n** and **tau_s**
are
written by the :doc:`static_sproj` module. The output variable **coulomb** has the same units as the
input stress,
namely dyne/cm² (0.1 Pa).


Required Arguments
------------------

.. _-G:

**-G**\ *ingrid*
    Input static synthesis file. The file must contain the **sigma_n** and **tau_s** variables;
    run the :doc:`static_sproj` module first.

.. _-F:

**-F**\ *friction*
    Dimensionless effective friction coefficient, which must be finite and nonnegative.
