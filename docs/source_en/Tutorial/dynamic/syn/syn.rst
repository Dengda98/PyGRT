Synthesize dynamic displacements
================================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`syn.tar.gz <syn.tar.gz>` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

.. _warning_src_zdir:
.. warning:: 

    **In focal-mechanism parameters (such as those for single-force and moment-tensor sources),
    the Z axis is positive downward.**

The main Python method for synthesizing dynamic displacements is
:meth:`syn() <pygrt.pymod.PyModel1D.syn>`; on the command line, use the :doc:`/Module/syn` module.

Use the Green's functions computed in the preceding section to synthesize dynamic displacements
(synthetic seismograms). For convenience, all examples here use Green's functions for the milrow
model, with a source depth of 2 km, a receiver at the surface, an epicentral distance of 10 km,
and an azimuth of 30°.
To reuse previously computed Green's functions, specify only ``grn`` when constructing
:class:`~pygrt.pymod.PyModel1D`; ``modelpath`` is no longer needed:

.. literalinclude:: run.py
    :language: python
    :start-after: BEGIN REUSE GRN
    :end-before: END REUSE GRN

Given the three-component Green's functions :math:`W_m(t), Q_m(t), V_m(t)`, the three-component
displacements :math:`u_z(t), u_r(t), u_\theta (t)` are synthesized as

.. math:: 

   \left\{
   \begin{aligned}
    u_z(t) &= D(t) * \left[ \sum_{m=0}^{m=2} A_m W_m(t) \right] \\
    u_r(t) &= D(t) * \left[ \sum_{m=0}^{m=2} A_m Q_m(t) \right] \\
    u_\theta (t) &= D(t) * \left[ \sum_{m=1}^{m=2} A_{m+3} V_m(t) \right]
    \end{aligned}
   \right.

Here, :math:`D(t)` is the complete source time function, describing the force-loading or
fault-rupture process, and :math:`*` denotes convolution. The directional factors :math:`A_m`
depend on azimuth and focal mechanism. The directional factors for :math:`u_z, u_r` are identical,
whereas those for :math:`u_\theta` satisfy

.. math:: 

    A_{m+3} = \frac{d A_m}{d (m\theta)}, m=1,2
    
where :math:`m` is the order and :math:`\theta` is the azimuth.


.. note:: 

    The synthesized displacements are in :math:`\text{cm}`.


.. _dynamic-syn-sources:

Different sources
-----------------

The CLI and Python function automatically infer the source type from the source parameters
provided. Only one set of source-specific parameters may be specified at a time;
incomplete or mixed parameter sets cause an error.
All examples in this section are point sources. Explosion, shear, tensile, and moment-tensor
sources use step responses, whereas single-force sources use impulse responses.


.. tabs::

    .. group-tab:: CLI

        There are two ways to specify the Green's-function path for the :command:`grt` command:

        + Point **-G** directly to the Green's-function subdirectory for an epicentral distance
          of 10 km, for example ``-GGRN/milrow_2_0_10``. The subdirectory already determines
          the source depth, station depth, and epicentral distance, so **-Ds/-Dr/-R**
          must not be set.
        + Point **-G** to the library root, for example ``-GGRN``, and provide the target
          depths and epicentral distance. Linear interpolation is used by default;
          **-i0** switches to nearest-neighbor queries. Linear interpolation first aligns
          the P-wave first arrivals of the corner-node waveforms with the first arrival
          at the target location using integer sample shifts, then forms a weighted sum.
          Target values need not coincide with sample nodes, but must lie within the library
          range. This example has only one value each for source depth and station depth,
          so **-Ds/-Dr** may be omitted; for example, **-R7** synthesizes displacement at
          7 km between the existing 5 km and 8 km nodes.

        The examples in this section use the first approach; the second is also provided
        in comments in the script.

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN SYN SOURCES
            :end-before: END SYN SOURCES


    .. group-tab:: Python

        The Python example queries the library root by target depth and epicentral distance,
        using linear interpolation by default; set ``interpolate=False`` to use nearest neighbor.
        For example, ``dist=7.0`` does not require an existing 7 km node, as long as it lies
        within the library's distance range. The parameter for a dimension with only one
        sampled value may be omitted, but that dimension remains restricted to that value.

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN SYN SOURCES
            :end-before: END SYN SOURCES


.. figure:: syn_sources.svg
    :align: center
     
    Z-component displacements for different source parameters
     


Component rotation
------------------
**PyGRT** outputs ZRT components (cylindrical coordinates) by default. Parameters can be set
to output ZNE components instead; the following example uses a shear source.

.. tabs::  

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN ZNE
            :end-before: END ZNE

    .. group-tab:: Python 

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN ZNE
            :end-before: END ZNE


.. figure:: syn_dc_zne.svg
   :align: center


Convolution with time functions
-------------------------------
**PyGRT** provides built-in source time functions such as parabolic, trapezoidal, and asymmetric
cosine pulses, and also supports custom time functions. Taking a shear source as an example,
we compute the step response and convolve it with an area-normalized time function.
Its cumulative integral describes the fault-slip process, and the synthesized result is displacement.
Custom time functions accept either one column of amplitudes or two columns containing time (s)
and amplitude. Two-column input is linearly interpolated to the sampling interval *dt*.
The program automatically normalizes the area of custom time functions.

The example convolves the **-M33/50/120** shear source separately with triangular and
asymmetric cosine pulses, both of duration 0.6 s. The triangular pulse has a 0.3 s rise,
a 0.3 s fall, and no plateau; the asymmetric cosine pulse has a 0.1 s rise and a 0.5 s fall,
with its peak at 0.1 s.

.. tabs::  

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN TIME FUNC
            :end-before: END TIME FUNC

        The generated time function is saved in SAC format in the corresponding directory
        as :file:`sig.sac`.

    .. group-tab:: Python 

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN TIME FUNC
            :end-before: END TIME FUNC

        The generated time function is saved in SAC format in the corresponding directory
        as :file:`sig.sac`.

.. figure:: syn_dc_trig.svg
   :align: center

   Triangular moment-rate waveform and its synthesized displacement
   (0.3 s rise, 0 s plateau, 0.3 s fall)

.. figure:: syn_dc_cosine.svg
   :align: center

   Asymmetric cosine moment-rate waveform and its synthesized displacement
   (0.1 s rise, 0.5 s fall)


Time integration and differentiation of displacement
----------------------------------------------------
The orders of time integration and differentiation can be specified during synthesis;
these operations have already been used in :ref:`Different sources <dynamic-syn-sources>`.
For an explanation of how integration/differentiation changes the physical units of the result,
see :doc:`../disp_vel/disp_vel`.


.. tabs::  

    .. group-tab:: CLI

        **-I** and **-J** in the :doc:`/Module/syn` module specify the orders of time integration
        and differentiation, respectively; for example, **-I1** means integrate once.

    .. group-tab:: Python 

        ``integrate_order`` and ``differentiate_order`` in
        :meth:`syn() <pygrt.pymod.PyModel1D.syn>` specify the orders of time integration
        and differentiation, respectively.
