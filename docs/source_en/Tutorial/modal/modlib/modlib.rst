Build a surface-wave Green's function library and model finite faults
=====================================================================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`modlib.tar.gz <modlib.tar.gz>` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

Surface-wave Green's functions are a type of dynamic Green's function.
First, the :doc:`/Module/eigenv` module computes dispersion results;
then the :doc:`/Module/modsum` module computes Green's functions by modal summation.
The output directory format of the :doc:`/Module/modsum` module is **identical** to that
of the :doc:`/Module/greenfn` module. The methods for selecting depths and epicentral distances
when building a library and performing synthesis are therefore the same and are only outlined here.

Build a surface-wave Green's function library
---------------------------------------------

First compute Rayleigh- and Love-wave dispersion results with the :doc:`/Module/eigenv` module,
then call the :doc:`/Module/modsum` module for each wave type. Both calls may write to the same
output root directory: Rayleigh waves provide the Z and R components, and Love waves provide
the T component, together yielding complete surface-wave Green's functions.

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN LIBRARY
            :end-before: END LIBRARY

        ``-N0`` computes only the fundamental mode; for more modes, use ``-N``
        or specify a mode range.

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN LIBRARY
            :end-before: END LIBRARY

Here we compute two source depths of 2 and 4 km, two station depths of 0 and 2 km,
and three epicentral distances of 80, 100, and 120 km.
The program iterates over all combinations, producing directories such as ``GRN/milrow_4_2_100/``.

.. warning::

   When computing dispersion with the :doc:`/Module/eigenv` module for this purpose,
   you must use ``-Ff1/f2/df`` to generate uniformly spaced frequencies;
   the period-based ``+p`` form cannot be used.
   This is required for the inverse Fourier transform in the :doc:`/Module/modsum` module.

Model finite faults
-------------------

Because the Green's function libraries have the same path layout, all synthesis-related usage
is identical to :doc:`/Tutorial/dynamic/dynlib/dynlib` and is not repeated here.
To compute spatial derivatives and stress, use **-e** in the :doc:`/Module/modsum` module
when building libraries for both wave types, or set *calc_upar=True* in the Python interface.
