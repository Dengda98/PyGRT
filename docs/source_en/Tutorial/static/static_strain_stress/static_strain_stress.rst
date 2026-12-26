Compute static displacement gradients and derived quantities
============================================================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`static_strain_stress.tar.gz <static_strain_stress.tar.gz>` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

Static displacement gradients are computed in the same way as
:doc:`dynamic solutions </Tutorial/dynamic/strain_stress/strain_stress>`.
Spatial-derivative calculations must be enabled at both the
:doc:`/Tutorial/static/static_gfunc/static_gfunc` and
:doc:`/Tutorial/static/static_syn/static_syn` stages.
Add **-e** on the command line, or set **calc_upar=True** in Python.

Once displacement gradients are obtained, the strain tensor, dilatation, rotation tensor,
and stress tensor can be computed separately.
Results are written back as additional variables to the original static-displacement NetCDF file.

The following example uses a two-dimensional receiver grid;
the same method also applies to arbitrary receivers.


.. tabs:: 

    .. group-tab:: CLI

        Use ``ncdump -h`` to inspect the newly added variables.
        
        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN
            :end-before: END


    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN
            :end-before: END

-------------

.. figure:: static_strain.svg
    :align: center 

-------------

.. figure:: static_dilatation.svg
    :align: center
    :width: 50%

-------------

.. figure:: static_rotation.svg
    :align: center 

-------------

.. figure:: static_stress.svg
    :align: center 


Because the field points are at the ground surface (a free surface), all stress components
acting on the Z-normal plane are zero (very small nonzero values arise from floating-point
errors), consistent with theory.


After obtaining the stress tensor, stress projection and Coulomb stress changes can also
be computed using the :doc:`/Module/static_sproj` and :doc:`/Module/static_coulomb` modules,
respectively. Projection is determined by the strike, dip, and rake of the **receiver fault**,
which are set independently of the focal mechanism.
Here we use a receiver-fault strike of 90°, dip of 60°, and rake of 0° to project the stress
tensor above into normal stress changes and shear stress changes along the slip direction.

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

The results **sigma_n** and **tau_s** are written back to ``stsyn_dc_zne.nc``.
Normal stress is positive for opening, and shear stress is positive in the receiver-fault
slip direction. Then, using an effective friction coefficient of 0.4, compute the Coulomb
stress change:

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

The result is written back to the same file as the **coulomb** variable,
in the same units as stress: dyne/cm² (0.1 Pa).


.. figure:: static_coulomb.svg
    :align: center

    From left to right: shear, normal, and Coulomb stress changes; plotting units are MPa
