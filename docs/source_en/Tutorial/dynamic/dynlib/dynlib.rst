Build a dynamic Green's function library and model finite faults
================================================================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`dynlib.tar.gz <dynlib.tar.gz>` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

For a fixed model, saving Green's functions for different source depths, receiver depths,
and epicentral distances as a library allows them to be reused for synthesis with different
focal mechanisms, finite faults, and receivers.

Build a dynamic Green's function library
----------------------------------------

This section first considers stations at the surface, with the receiver depth fixed at 0 km,
so only two dimensions are sampled: **source depth** and **epicentral distance**.

A **Green's function library** must meet the following requirements:

* The directory must contain the model file.
* It must contain results for only one model, covering every combination of the selected
  source-depth and epicentral-distance samples.
* All nodes must use the same time parameters, including the number of samples and sampling interval.
* It must contain the elementary Green's functions required by the target source type;
  spatial derivatives are also required to compute quantities such as stress.

The sampling range must cover the depths of all subsources and the actual epicentral distances
from each subsource to the surface receivers. The spatial sampling intervals affect interpolation
accuracy, but more samples require more computation time and disk space, so choose them appropriately.
Each axis may be nonuniformly spaced.

The following example computes all combinations of source depths from 2 to 6 km and epicentral
distances from 2 to 36 km, using 512 time samples at an interval of 0.1 s, and computes both
Green's functions and their spatial derivatives.

.. tabs::

    .. group-tab:: CLI

        Use the :doc:`/Module/greenfn` module to build the library in one run.
        **-Dr0** fixes the receivers at the surface, **-Ds/-R** specify the source-depth and
        epicentral-distance samples, and **-e** also computes spatial derivatives.

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN GRN
            :end-before: END GRN

    .. group-tab:: Python

        Call :meth:`greenfn() <pygrt.pymod.PyModel1D.greenfn>` to compute all combinations
        of depths and distances at once.

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN GRN
            :end-before: END GRN

The output root directory is ``GRN``, with one SAC subdirectory for each depth-distance combination:

.. code-block:: text

    GRN/
    ├── mod3_2_0_2/
    │   ├── DDZ.sac
    │   └── ...
    ├── mod3_2_0_4/
    └── ...

Subdirectories are named ``{model}_{depsrc}_{deprcv}_{dist}``, corresponding to the model name,
source depth, receiver depth, and epicentral distance, respectively.
Synthesis from the library root uses linear interpolation by default; nearest-neighbor queries
are also supported. Linear interpolation first aligns the P-wave first arrivals of the waveforms
synthesized at the corner nodes with the P-wave first arrival at the actual source-receiver
locations, using shifts that are integer multiples of the sampling interval, then sums them
with spatial weights. The target depth and epicentral distance need not coincide with sample
nodes, but must lie within the library range.

Use a finite-fault source
-------------------------

**When using a finite-fault source, output is restricted to the ZNE coordinate system.**

You can define the finite-fault discretization, time function of each subfault, and rupture delays
yourself, or obtain them from other sources and convert them to the |sCoulomb| format.
This example uses the :doc:`/Module/faultdiv` module to quickly generate 1×1 km subfaults
and simple rupture delays. Each subfault uses a cosine time function with a 1 s rise and a
1 s fall, and rupture propagates outward from the fault-plane center at 2.5 km/s.
The first few lines of the file are:

.. literalinclude:: fault_rupture.inp
    :language: text
    :lines: 1-5


.. figure:: fault.svg
    :align: center

    Horizontal projection and three-dimensional geometry of the discretized source fault

This example computes step displacements and their spatial derivatives at surface stations,
then computes the stress tensor and projects it onto a receiver plane with strike 90°,
dip 60°, and rake 0° to obtain normal stress and tangential (shear) stress along the slip direction.
Finally, Coulomb stress is computed using an effective friction coefficient of 0.4.

.. tabs::

    .. group-tab:: CLI

        Use **-C** in the :doc:`/Module/syn` module to read the finite source;
        **+i0/0** preserves the existing discretization in the file.
        Do not set a global **-D**, so that the time functions and delays on individual lines
        are retained. Library queries use linear interpolation by default;
        **-i0** switches to nearest neighbor.

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN SRC SYN
            :end-before: END SRC SYN

    .. group-tab:: Python

        Read the finite source through ``src_fault`` in
        :meth:`syn() <pygrt.pymod.PyModel1D.syn>`;
        ``src_fault_size=(0, 0)`` preserves the existing discretization.
        Do not set a global ``time_function``, so that the time functions and delays on
        individual lines are retained. Library queries use linear interpolation by default;
        ``interpolate=False`` switches to nearest neighbor.

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN SRC SYN
            :end-before: END SRC SYN

.. figure:: syn_ff.svg
    :align: center

    Three-component displacement

.. figure:: coulomb.svg
    :align: center

    Changes in tangential stress, normal stress, and Coulomb stress

Use a finite receiver fault
---------------------------

The :doc:`/Module/syn` module and :meth:`syn() <pygrt.pymod.PyModel1D.syn>` also accept a
finite receiver fault, **essentially defining multiple receivers in a batch**.
Reception can be at the center of the entire fault, or at the center of each subfault after
discretization.

**The Green's function library above has a fixed receiver depth of 0 km. Since the receiver
fault includes subsurface receivers, the library must be expanded along the receiver-depth
dimension.** The actual epicentral distances from each subsource to the receivers must also
remain within the library range.

Receiver faults use the same |sCoulomb| file format as source faults, but only **Kode=100**
is supported. Slip does not enter the displacement calculation, and source time functions
and delays at the ends of lines are ignored. Geometry and rake are saved with the results
for subsequent stress projection; if rake is undefined, it must be supplied during projection,
or it can be specified in advance using the **rake** format.

A finite source and a finite receiver fault can also be used together in the same synthesis;
this usually requires a Green's function library spanning all three spatial
dimensions. Postprocessing is the same as for a point source.
