Build a static Green's function library and model finite faults
===============================================================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`stlib.tar.gz <stlib.tar.gz>` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

A static Green's function library can likewise be reused for synthesis with different
focal mechanisms and receiver positions. All sampled results are saved in a single |NetCDF| file.

Build a static Green's function library
---------------------------------------

This section first considers stations at the ground surface, with receiver depth fixed
at 0 km. Thus, only the **source depth** and **epicentral distance** dimensions are sampled.

Using the same model, compute all combinations of the selected source-depth and
epicentral-distance samples. The library must cover the depths of all subsources
and the actual epicentral distances from each subsource to the surface receivers;
the sampling intervals should be small enough to ensure interpolation accuracy.

This example computes all combinations of source depths of 2–6 km and epicentral distances
of 0–36 km. Spatial derivatives of displacement are computed as well, for subsequent
calculation of stress and other physical quantities.

.. tabs::

    .. group-tab:: CLI

        Build the library in one call to the :doc:`/Module/static_greenfn` module.
        **-Dr0** fixes receivers at the surface, **-Ds/-R** specify the source-depth
        and epicentral-distance samples, and **-e** also computes spatial derivatives.

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN GRN
            :end-before: END GRN

    .. group-tab:: Python

        Call :meth:`static_greenfn() <pygrt.pymod.PyModel1D.static_greenfn>`
        to compute all depth and distance combinations at once.

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN GRN
            :end-before: END GRN

Results are saved to ``stgrn.nc``, containing multiple source-depth samples and
one-dimensional epicentral-distance samples, with receiver depth fixed at 0 km.
Static synthesis automatically performs linear interpolation in source depth and
source–receiver epicentral distance. Target values need not coincide with sampling nodes,
but must not fall outside the library's range.

Use a finite-fault source
-------------------------

**When using a finite-fault source, output is restricted to the ZNE coordinate system.**

The finite source is described by a fault file in |sCoulomb| format. During synthesis,
the results of point sources at the centers of all subfaults are summed.
Static solutions depend only on the final slip and do not require rupture time functions
or delays. This example uses the following fault:

.. literalinclude:: fault.inp
    :language: text


.. figure:: fault.svg
    :align: center

    Horizontal projection and three-dimensional geometry of the source fault

This example subdivides the fault at 1 km intervals along both strike and dip,
and computes ZNE displacements and spatial derivatives on a surface grid.

.. tabs::

    .. group-tab:: CLI

        In the :doc:`/Module/static_syn` module, **-C** specifies the finite source,
        and **+i** sets the subdivision size.
        **-X/-Y** specify the northward and eastward receiver grids, respectively.

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN SRC SYN
            :end-before: END SRC SYN

    .. group-tab:: Python

        Read the finite source using *src_fault* in
        :meth:`static_syn() <pygrt.pymod.PyModel1D.static_syn>`.

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN SRC SYN
            :end-before: END SRC SYN

Results are saved to ``stsyn_ff.nc``. Stress, stress projection, and Coulomb stress
are computed in the same way as for point sources. Here we again use an effective friction
coefficient of 0.4; see :doc:`/Tutorial/static/static_strain_stress/static_strain_stress`
for the procedure.

.. tabs::

    .. group-tab:: CLI

        Use the :doc:`/Module/static_stress`, :doc:`/Module/static_sproj`, and
        :doc:`/Module/static_coulomb` modules in sequence.

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN COULOMB
            :end-before: END COULOMB

    .. group-tab:: Python

        Call :func:`static_stress() <pygrt.tensor.static_stress>`,
        :func:`static_sproj() <pygrt.tensor.static_sproj>`, and
        :func:`static_coulomb() <pygrt.tensor.static_coulomb>` in sequence.

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN COULOMB
            :end-before: END COULOMB

.. figure:: disp.svg
    :align: center

    Colors indicate vertical displacement Z, arrows indicate horizontal displacements E and N,
    and black lines mark the top edges of the source faults

.. figure:: coulomb.svg
    :align: center

    Shear, normal, and Coulomb stress changes, respectively

Use finite receiver faults
--------------------------

The :doc:`/Module/static_syn` module and
:meth:`static_syn() <pygrt.pymod.PyModel1D.static_syn>` also accept finite receiver faults,
essentially defining multiple receivers in a batch.
Receivers can be placed at the center of each whole fault, or at each subfault center
after subdivision.

**The Green's function library above has receiver depth fixed at 0 km.
If a receiver fault includes subsurface receivers, the library must be expanded along
the receiver-depth dimension to cover all receiver depths, forming sampling combinations
in three dimensions: source depth, receiver depth, and epicentral distance.**
The actual epicentral distances from each subsource to the receivers must also remain
within the library's range.

Receiver faults use the same |sCoulomb| file format as source faults,
but only **Kode=100** is supported.
Slip is not used in displacement calculations, and source time functions and delays
at the ends of lines are ignored.
Geometry and rake are saved with the results for subsequent stress projection;
if rake is undefined, it must be supplied at the projection stage,
or it can be specified beforehand using **rake** format.

Finite source faults and finite receiver faults can also be used together in a single
synthesis calculation. Postprocessing is the same as for point sources.
