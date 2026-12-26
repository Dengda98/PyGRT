Compute dynamic displacement gradients and derived quantities
=============================================================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`strain_stress.tar.gz <strain_stress.tar.gz>` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

The displacement gradient describes how displacement varies with spatial position.
It can be used to compute the strain tensor, dilatation, and rotation tensor;
combining it with the constitutive relation of the medium also gives the stress tensor.

To compute displacement gradients, enable spatial derivatives in both the
:doc:`/Tutorial/dynamic/gfunc/gfunc` and :doc:`/Tutorial/dynamic/syn/syn` stages.
Add **-e** on the command line, or set **calc_upar=True** in Python.

Compute Green's functions and their spatial derivatives
-------------------------------------------------------

First compute the vertical and radial partial derivatives of the Green's functions,
:math:`\partial z,\partial r` [#partial]_.

.. [#partial] :math:`\partial z,\partial r,\partial \theta` are shorthand for
    :math:`\dfrac{\partial}{\partial z},\dfrac{\partial}{\partial r},\dfrac{\partial}{\partial \theta}`.

Compute Green's functions and their spatial derivatives for the :file:`milrow` model,
with a source depth of 2 km, a receiver at the surface, and an epicentral distance of 30 km,
using 1500 samples at a sampling interval of 0.02 s.

.. tabs:: 

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN GRN
            :end-before: END GRN

        Under :rst:dir:`GRN/milrow_2_0_30/`, filenames beginning with "r" and "z" indicate
        :math:`\partial r` and :math:`\partial z`, respectively.

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN GRN
            :end-before: END GRN

        Channel names beginning with "r" and "z" indicate :math:`\partial r` and
        :math:`\partial z`, respectively.


.. note:: 

    Units of the spatial derivatives computed at the Green's-function stage:

    + Explosion source: :math:`10^{-25} \, /\text{dyne} \cdot \text{cm}`  
    + Single-force source: :math:`10^{-20} \, /\text{dyne}`
    + Shear source: :math:`10^{-25} \, /\text{dyne} \cdot \text{cm}`  
    + Moment-tensor source: :math:`10^{-25} \, /\text{dyne} \cdot \text{cm}`  


Synthesize displacements and their spatial derivatives
------------------------------------------------------

During displacement synthesis, the program also computes the tangential derivative
:math:`\partial \theta / r`, giving spatial derivatives of displacement in all three directions.

Assume a shear source with fault strike 33°, dip 50°, rake 120°, scalar seismic moment
1e24 dyne·cm, and azimuth 30°. This section uses a step source convolved with an asymmetric
cosine pulse with a 0.5 s rise and a 1.5 s fall.

.. tabs:: 

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN SYN DC
            :end-before: END SYN DC

        Under :rst:dir:`syn_dc/`, filename prefixes "r", "z", and "t" indicate
        :math:`\partial r`, :math:`\partial z`, and :math:`\partial \theta / r`, respectively.

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN SYN DC
            :end-before: END SYN DC

        Channel-name prefixes "r", "z", and "t" indicate :math:`\partial r`,
        :math:`\partial z`, and :math:`\partial \theta / r`, respectively.


The spatial derivatives computed above are in cylindrical coordinates, with the angular term
expressed as :math:`r^{-1}\partial_\theta`. To obtain spatial derivatives in Cartesian
coordinates, select ZNE output (:math:`x` points north and :math:`y` points east).
The filename and channel-name prefixes then change from **z/r/t** to **z/n/e**.

.. tabs:: 

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN ZNE
            :end-before: END ZNE

        Under :rst:dir:`syn_dc_zne/`, filename prefixes "z", "n", and "e" indicate
        :math:`\partial z`, :math:`\partial x`, and :math:`\partial y`, respectively.

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN ZNE
            :end-before: END ZNE

        Channel-name prefixes "z", "n", and "e" indicate :math:`\partial z`,
        :math:`\partial x`, and :math:`\partial y`, respectively.

        .. warning::

            Do not use ObsPy's Stream.rotate() method to rotate spatial derivatives of displacement.


.. note:: 

    The spatial derivatives of the synthesized displacement are dimensionless (unit 1).


Compute quantities derived from the displacement gradient
---------------------------------------------------------

The strain and stress tensors are symmetric, each with 6 independent output components.
The rotation tensor is antisymmetric, with 3 independent output components.
Dilatation is a scalar.

The program selects the coordinate system for tensor output by checking the filenames/channel
names for :math:`\dfrac{\partial u_x}{\partial x}`: if it is present, ZNE coordinates are
used; otherwise, ZRT coordinates are used. **It is therefore recommended to use only one
coordinate system per results directory**, as above, where the results are saved separately
in :rst:dir:`syn_dc/` and :rst:dir:`syn_dc_zne/`.

Strain tensor
~~~~~~~~~~~~~
From the geometric equations (strain-displacement relations) [#covariant]_

.. math:: 

    e_{ij} = \dfrac{1}{2} \left( u_{i,j} + u_{j,i} \right) = \dfrac{1}{2} \left( \dfrac{\partial u_i}{\partial x_j} + \dfrac{\partial u_j}{\partial x_i}  \right)


.. tabs:: 

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN STRAIN
            :end-before: END STRAIN

        Files named :file:`strain_??.sac` are generated in the original
        :rst:dir:`syn_dc_zne/` directory, with component names such as ZZ and ZN in the filenames.

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN STRAIN
            :end-before: END STRAIN

        Tensor results are written to :file:`strain_??.sac` in the original synthesis directory.
        Channel names are the component names, such as ZZ and ZN.
        Strain, rotation, and stress are distinguished by filename prefixes.
        Use :file:`strain_*.sac` to read only strain components.

.. figure:: strain.svg
    :align: center


Dilatation
~~~~~~~~~~

Dilatation is the trace of the strain tensor, :math:`e_{ZZ} + e_{NN} + e_{EE}`,
and is independent of the coordinate system. The :doc:`/Module/dilatation` module can
compute this scalar directly from displacement and its spatial derivatives in the synthesis
directory, without first running the :doc:`/Module/strain` module.
The result is saved as :file:`syn_dc_zne/dilatation.sac`.

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN DILATATION
            :end-before: END DILATATION

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN DILATATION
            :end-before: END DILATATION

.. figure:: dilatation.svg
    :align: center


Rotation tensor
~~~~~~~~~~~~~~~
From the rotation-displacement relations [#covariant]_

.. math:: 

    w_{ij} = \dfrac{1}{2} \left( u_{i,j} - u_{j,i} \right) = \dfrac{1}{2} \left( \dfrac{\partial u_i}{\partial x_j} - \dfrac{\partial u_j}{\partial x_i}  \right)

.. tabs:: 

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN ROTATION
            :end-before: END ROTATION

        Files named :file:`rotation_??.sac` are generated in the original
        :rst:dir:`syn_dc_zne/` directory, with component names ZN, ZE, and NE in the filenames.

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN ROTATION
            :end-before: END ROTATION

        Tensor results are written to :file:`rotation_??.sac` in the original synthesis directory.
        Channel names are the component names, such as ZN, ZE, and NE.

.. figure:: rotation.svg
    :align: center


Stress tensor
~~~~~~~~~~~~~
From the constitutive equations for an isotropic medium [#covariant]_

.. math:: 

    \sigma_{ij} = \lambda \delta_{ij} e_{kk} + 2 \mu e_{ij} = \lambda \delta_{ij} u_{k,k} + \mu \left( u_{i,j} + u_{j,i} \right)


.. tabs:: 

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN STRESS
            :end-before: END STRESS

        Files named :file:`stress_??.sac` are generated in the original
        :rst:dir:`syn_dc_zne/` directory, with component names such as ZZ and ZN in the filenames.

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN STRESS
            :end-before: END STRESS

        Tensor results are written to :file:`stress_??.sac` in the original synthesis directory.
        Channel names are the component names, such as ZZ and ZN.

.. figure:: stress.svg
    :align: center


.. note:: 

    The computed stresses are in :math:`\frac{\text{dyne}}{\text{cm}^2} = 0.1 \text{Pa}`.


The receiver lies at the surface (a free surface), so the **ZZ, ZN, and ZE** stress components
are theoretically zero. The vertical axes for these components in the figure are set using
the overall stress scale, to prevent automatic scaling from magnifying tiny numerical residuals.


Once the stress tensor is obtained, stress projection and Coulomb stress changes can be
computed using the :doc:`/Module/sproj` and :doc:`/Module/coulomb` modules, respectively.
The projection is determined by the strike, dip, and rake of the **receiver fault**, which
are set independently of the focal mechanism. Here the receiver fault has strike 90°,
dip 60°, and rake 0°; the stress tensor above is projected to obtain normal stress changes
and shear stress changes along the slip direction.

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN SPROJ
            :end-before: END SPROJ

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN SPROJ
            :end-before: END SPROJ

The results are saved as ``sigma_n.sac`` and ``tau_s.sac``.
Normal stress is positive for opening, and shear stress is positive along the receiver fault's
slip direction. Then use an effective friction coefficient of 0.4 to compute the Coulomb stress change:

.. math::

    \Delta CFS = \Delta \tau_\mathrm{s} + \mu^{'} \Delta \sigma_\mathrm{n}

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN COULOMB
            :end-before: END COULOMB

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN COULOMB
            :end-before: END COULOMB

The result is saved as ``coulomb.sac``, in the same stress units, dyne/cm² (0.1 Pa).

.. figure:: coulomb.svg
    :align: center

    Shear stress, normal stress, and Coulomb stress changes from top to bottom, plotted in MPa


.. [#covariant] This applies only to ZNE coordinates. Covariant derivatives must be considered
    for ZRT coordinates; the program accounts for them, and their formulas are not presented here.
