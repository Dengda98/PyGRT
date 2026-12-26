Compute surface-wave Green's functions
======================================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`surface_wave.tar.gz <surface_wave.tar.gz>` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

By the residue theorem, the contribution to the wavenumber integral at each eigenvalue
can be expressed analytically. Summing contributions from multiple eigenvalues gives
surface-wave Green's functions; this is known as the **Modal Summation Method**.
The derivation and explicit formulas are given in |yao2026p| and are not repeated here.

Use the :doc:`/Module/modsum` module on the command line,
or :meth:`PyModel1D.modsum() <pygrt.pymod.PyModel1D.modsum>` in Python.
The calculation uses the dispersion results from the :doc:`/Module/eigenv` module
and the model embedded in them. The :doc:`/Module/modsum` module saves waveforms
in the same format as the :doc:`/Module/greenfn` module.

Example program
---------------

Consider the :file:`milrow` model with a source depth of 2 km, a receiver at the surface,
and an epicentral distance of 100 km. Compare full-wave waveforms for a dislocation source
with surface-wave waveforms for different modes.
The time-domain duration and sampling interval of the surface-wave waveforms are determined
indirectly by the frequency-domain settings in the :doc:`/Module/eigenv` module:
*T = 1 / df*, *dt = 1 / (2\*fmax)*.

.. tabs::

    .. group-tab:: CLI

        If you plan to run this module repeatedly, use **-I** with the :doc:`/Module/eigenv`
        module to avoid recomputing the GRT reference-layer indices
        (the *ciref* variable in the NetCDF file).

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN
            :end-before: END

    .. group-tab:: Python

        If *output_path* is not explicitly passed to
        :meth:`modsum() <pygrt.pymod.PyModel1D.modsum>`, results are written to the *grn*
        root directory specified when constructing :class:`~pygrt.pymod.PyModel1D`.
        As in the CLI example, the example below specifies a separate output directory
        for each mode selection.

        If you plan to call this function repeatedly, set *build_iref=True* when calling
        :meth:`eigenv() <pygrt.pymod.PyModel1D.eigenv>` to avoid recomputing the GRT
        reference-layer indices
        (the *ciref* variable in the NetCDF file).

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN
            :end-before: END


In the following figures, dashed lines show full-wave solutions and solid lines show
surface-wave solutions.

+ **Mode 0 surface waves**

.. figure:: compare_0.svg

+ **Mode 1 surface waves**

.. figure:: compare_1.svg

+ **Mode 2 surface waves**

.. figure:: compare_2.svg


+ **Surface waves for all modes**

.. figure:: compare_all.svg
