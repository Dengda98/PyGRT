Compute dispersion curves
=========================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`eigenvalue.tar.gz <eigenvalue.tar.gz>` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

.. note::

    Since v0.19.1, both Rayleigh and Love waves use the Fast Delta Matrix (FDM)
    to define the secular function by default (|buchen1996|).
    Rayleigh waves use adaptive root finding (|ars2026|). For Love waves,
    Sturm-Liouville theory is used to determine the number of zeros in an interval
    by counting displacement nodes; a general root-finding algorithm then locates the zeros.

The phase velocity at each point on a dispersion curve is called a surface-wave eigenvalue.
To compute surface-wave phase-velocity dispersion curves, use the :doc:`/Module/eigenv` module
on the command line, or :meth:`PyModel1D.eigenv() <pygrt.pymod.PyModel1D.eigenv>` in Python.

The following examples use this layered model, saved in a file named :file:`mod2`:

.. literalinclude:: mod2
    :language: text


Example program
---------------

Compute dispersion curves for all Rayleigh- and Love-wave modes in the :file:`mod2` model,
for frequencies below 5 Hz at an interval of 0.01 Hz.

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN DISPERSION
            :end-before: END DISPERSION

        For a quick look, use the :doc:`/Module/disp2asc` module to convert dispersion
        results from |NetCDF| to text format, making them easy to inspect and plot with |GMT|.

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN DISPERSION
            :end-before: END DISPERSION

        Use :func:`read_dispersion() <pygrt.io.read_dispersion>` to read the dispersion results.


The results are exported separately in |NetCDF| classic format.


.. figure:: dispersion_py.svg

Plot secular functions
----------------------

Surface-wave eigenvalues can be found by searching for zeros of the secular function (|yao2026|).
Below, the :doc:`/Module/eigenv` module is used to plot the GRT and FDM secular functions
for Rayleigh and Love waves at 1 Hz.
Here **-T+u4** provides uniform sampling for plotting.

The GRT secular function is complex-valued; export it using **-G**
(set *use_opt=False* in Python):

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN SECFUNC GRT
            :end-before: END SECFUNC GRT

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN SECFUNC GRT
            :end-before: END SECFUNC GRT

.. figure:: grt_secfunc.svg
    :align: center

    GRT secular functions for Rayleigh and Love waves

The FDM secular function is real-valued; export it using the default settings:

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN SECFUNC FDM
            :end-before: END SECFUNC FDM

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN SECFUNC FDM
            :end-before: END SECFUNC FDM

.. figure:: fdm_secfunc.svg
    :align: center

    FDM secular functions for Rayleigh and Love waves; the imaginary parts are zero
