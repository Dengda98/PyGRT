.. include:: common_OPTs.rst_


okada
==================

Compute static displacement and its spatial derivatives in a homogeneous half-space
using Okada's analytical solution

Synopsis
--------

**grt okada** (point source)
|-H|\ *vp/vs/rho*
**-Ds**\ *depsrc*
|-S|\ [**u**]\ *scale*
|-O|\ *outgrid*
( |-X|\ *x1/x2/dx* |-Y|\ *y1/y2/dy* **-Dr**\ *deprcv* | |-Q|\ *file* | |-U|\ *faultparam* )
[ |-M|\ *strike/dip*\ [/\ *rake*] ]
[ |-N| ] [ **-e** ] [ **-s** ] [ **-h** ]

**grt okada** (finite fault)
|-H|\ *vp/vs/rho*
|-C|\ *faultparam*
|-O|\ *outgrid*
( |-X|\ *x1/x2/dx* |-Y|\ *y1/y2/dy* **-Dr**\ *deprcv* | |-Q|\ *file* | |-U|\ *faultparam* )
[ |-N| ] [ **-e** ] [ **-s** ] [ **-h** ]


Description
-----------

The :doc:`okada` module directly computes static displacement in a homogeneous elastic half-space.
The implementation follows NIED's `DC3D0/DC3D program documentation
<https://www.bosai.go.jp/e/dc3d.html>`__. The module supports buried point sources
and reads finite-fault files in |sCoulomb| format.
For background on the solution and the PyGRT workflow, see :doc:`/Okada_solution/okada`.

The :doc:`okada` module requires the following five types of information:

#. **Medium**: |-H| specifies the homogeneous half-space parameters; no Green's function library is
   needed
#. **Source location**: a point source is at the horizontal origin and requires a depth specified by
   **-Ds**; for a finite source, |-C| reads a fault file
#. **Receiver locations**: specify a regular grid with **-X/-Y/-Dr**, all three of which are
   required;
   alternatively, use |-Q| to read an arbitrary point list or |-U| to read finite receiver faults.
   Choose one of these three methods
#. **Focal mechanism and strength**: for a point source, |-S| sets the strength, and |-M| specifies
   the mechanism; the default is an explosion source;
   for a finite source, |-C| supplies locations, mechanisms, and strengths, so **-Ds/-S/-M** cannot
   also be specified
#. **Output**: |-O| specifies the NetCDF output file, |-N| selects ZNE components, and **-e** adds
   spatial derivatives of displacement

The global **layout** attribute of the output file distinguishes three receiver layouts:

* **grid**: a regular grid, with results stored in a two-dimensional **north/east** layout
* **points**: an arbitrary point list specified by |-Q|, with results stored along a one-dimensional **point**
  dimension;
  if receiver fault geometry is provided, pointwise **strike**, **dip**, and **rake** variables are
  also saved
* **faults**: finite receiver faults specified by |-U|, with results stored along a one-dimensional **point**
  dimension,
  together with fault-level geometry and subdivision information. **nfault** is the number of
  faults, and **offset** gives the end index of the receiver points for each fault;
  **stksize** and **dipsize** are the numbers of subfaults along strike and down dip, respectively

Both **points** and **faults** store **north**, **east**, and **depth** coordinates for each point.

Required Arguments
------------------

.. _-H:

**-H**\ *vp/vs/rho*
    Homogeneous half-space parameters. *vp* and *vs* are in km/s, and *rho* is in g/cm\ :sup:`3`.
    The legacy **-I** option is still accepted but produces a deprecation warning. Use |-H| instead.

.. include:: explain_-S.rst_

.. include:: explain_-Ogrid.rst_


Optional Arguments
------------------

.. _-Ds:

**-Ds**\ *depsrc*
    Point-source depth (km), which may be 0. Required in point-source mode and not allowed with
    |-C|.

.. _-Dr:

**-Dr**\ *deprcv*
    Receiver depth (km) for a regular grid, which may be 0. Required in grid mode and not allowed
    with |-Q| or |-U|.

.. include:: explain_-XYgrid.rst_

.. include:: explain_-Q.rst_

.. include:: explain_-Ufault.rst_

.. include:: explain_-Cfault.rst_


.. _-M:

**-M**\ *strike/dip*\ [/\ *rake*]
    Set the point-source focal mechanism, with angles in °. Omitting |-M| gives an explosion source;
    *strike/dip* specifies a tensile source;
    *strike/dip/rake* specifies a double-couple source. Not allowed with |-C|.

.. include:: explain_rot2ZNE.rst_

.. include:: explain_-esyn.rst_

.. include:: explain_-silent.rst_

.. include:: explain_-h.rst_


Examples
--------

+ :doc:`/Okada_solution/okada`
+ :doc:`/Gallery/ex18/ex18`
