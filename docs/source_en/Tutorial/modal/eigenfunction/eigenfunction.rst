Compute eigenfunctions, group velocities, and dispersion sensitivity kernels
============================================================================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`eigenfunction.tar.gz <eigenfunction.tar.gz>` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

The displacement and stress solutions corresponding to an eigenvalue are called eigenfunctions.
Energy integrals computed using variational theory then allow the group velocity and dispersion
sensitivity kernels to be calculated (|aki2009|; |yao2026|).

Use the :doc:`/Module/eigenfn` module on the command line,
or :meth:`PyModel1D.eigenfn() <pygrt.pymod.PyModel1D.eigenfn>` in Python.
The calculation uses the dispersion results from the :doc:`/Module/eigenv` module
and the model embedded in them.

First compute dispersion, as described in the previous section,
:doc:`/Tutorial/modal/eigenvalue/eigenvalue`.

.. tabs::

    .. group-tab:: CLI

        If you plan to run this module repeatedly, use **-I** with the :doc:`/Module/eigenv`
        module to avoid recomputing the GRT reference-layer indices
        (the *ciref* variable in the NetCDF file).

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN DISPERSION
            :end-before: END DISPERSION

    .. group-tab:: Python

        If you plan to call this function repeatedly, set *build_iref=True* when calling
        :meth:`eigenv() <pygrt.pymod.PyModel1D.eigenv>` to avoid recomputing the GRT
        reference-layer indices
        (the *ciref* variable in the NetCDF file).

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN DISPERSION
            :end-before: END DISPERSION


Eigenfunctions
--------------

Eigenfunctions output by the :doc:`/Module/eigenfn` module are normalized by the denominator
in the surface-wave synthesis formula. Amplitudes of the same component can therefore be
compared directly across modes and frequencies.

Below, we compute eigenfunctions for different modes at 1 Hz over a depth range of [0, 50] km,
with an interval of 0.1 km:

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN EIGENFN
            :end-before: END EIGENFN

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN EIGENFN
            :end-before: END EIGENFN

        Use :func:`read_eigenfunction() <pygrt.io.read_eigenfunction>` to read the eigenfunction results.


.. figure:: eigenfunction.svg

Group velocity
--------------

Compute the group velocities corresponding to the phase velocities of all modes:

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN GROUP
            :end-before: END GROUP

        The :doc:`/Module/disp2asc` module can also convert group-velocity dispersion
        from |NetCDF| to text format.

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN GROUP
            :end-before: END GROUP

        Use :func:`read_dispersion() <pygrt.io.read_dispersion>` to read the group-velocity results.


.. figure:: dispersion_py_group.svg


Dispersion sensitivity kernels
------------------------------

Compute phase- and group-velocity dispersion sensitivity kernels for the fundamental-mode
dispersion curve at different frequencies, with a depth interval of 0.2 km:

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN SENS
            :end-before: END SENS

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN SENS
            :end-before: END SENS

        Use :func:`read_sensitivity() <pygrt.io.read_sensitivity>` to read the sensitivity-kernel results.


+ **Phase-velocity dispersion sensitivity kernels**

.. grid:: 2

    .. grid-item::

        .. figure:: csens_R.svg
    
    .. grid-item::

        .. figure:: csens_L.svg


+ **Group-velocity dispersion sensitivity kernels**

.. grid:: 2

    .. grid-item::

        .. figure:: usens_R.svg
    
    .. grid-item::

        .. figure:: usens_L.svg

.. note:: 

    From the relationship between group velocity and phase velocity,

    .. math::

        U = \dfrac{c^2}{c - \omega \dfrac{\text{d} c}{\text{d} \omega}}

    the group-velocity sensitivity kernel is given by
    (where :math:`X` denotes :math:`\alpha/\beta/\rho`):

    .. math::

        \dfrac{\text{d} U}{\text{d} X} = \dfrac{U}{c} \left(2 - \dfrac{U}{c} \right) \dfrac{\text{d} c}{\text{d} X}
        + \omega \left( \dfrac{U}{c} \right)^2 \dfrac{\text{d}}{\text{d} \omega} \left(\dfrac{\text{d} c}{\text{d} X} \right)

    Computing group-velocity sensitivity kernels requires estimating the frequency partial
    derivative of the phase-velocity sensitivity kernels by finite differences in frequency.
    By default, the :doc:`/Module/eigenfn` module uses existing frequencies for differencing.
    Alternatively, use the **+s**\ *shift* suboption of **-K** to specify a frequency shift
    and recompute before differencing (the corresponding Python parameter is *usens_shift*, in Hz).
