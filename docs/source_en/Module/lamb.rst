.. include:: common_OPTs.rst_


lamb
==============

Compute the dynamic full-wave solution in a homogeneous elastic half-space
using generalized closed-form solutions to the three kinds of Lamb's problem

Synopsis
--------

**grt lamb** (point source)
|-H|\ *vp/vs/rho*
|-N|\ *nt/dt*
**-Ds**\ *depsrc*
|-S|\ [**u**]\ *scale*
|-O|\ *outdir*
( |-R|\ *dist* |-A|\ *azimuth* **-Dr**\ *deprcv* | |-Q|\ *file* | |-U|\ *faultparam* )
[ |-F|\ *fn/fe/fz* | |-M|\ *strike/dip[/rake]* | |-T|\ *Mxx/Mxy/Mxz/Myy/Myz/Mzz* ]
[ |-D|\ *tftype*\ [/*tfparams*][**+d**\ *delay*] ]
[ |-E|\ [**p**]\ *t0*\ [/*v0*] ] [ |-I|\ *odr* ] [ |-J|\ *odr* ]
[ **-n** ] [ **-e** ] [ **-s** ] [ |-L|\ *phases* ] [ |-P|\ *nthreads* ] [ **-h** ]

**grt lamb** (finite fault)
|-H|\ *vp/vs/rho*
|-N|\ *nt/dt*
|-C|\ *faultparam*
|-O|\ *outdir*
( |-R|\ *dist* |-A|\ *azimuth* **-Dr**\ *deprcv* | |-Q|\ *file* | |-U|\ *faultparam* )
[ |-D|\ *tftype*\ [/*tfparams*][**+d**\ *delay*] ]
[ |-E|\ [**p**]\ *t0*\ [/*v0*] ] [ |-I|\ *odr* ] [ |-J|\ *odr* ]
[ **-e** ] [ **-s** ] [ |-L|\ *phases* ] [ |-P|\ *nthreads* ] [ **-h** ]


Description
-----------

The :doc:`lamb` module requires the following five types of information:

#. **Medium and sampling**: |-H| specifies the homogeneous half-space parameters, and |-N| specifies
   the sample count and time interval; no Green's function library is needed
#. **Source location**: a point source is at the horizontal origin and requires a depth specified by
   **-Ds**; for a finite source, |-C| reads a fault file
#. **Station locations**: specify one receiver with **-R/-A/-Dr**, all three of which are required;
   alternatively, use |-Q| to read an arbitrary point list or |-U| to read finite receiver faults.
   Choose one of these three methods
#. **Focal mechanism and strength**: for a point source, |-S| sets the strength, and the mechanism
   is optionally specified by |-M|, |-F|, or |-T|; the default is an explosion source;
   for a finite source, |-C| supplies locations, mechanisms, and strengths, so **-Ds/-S/-M/-F/-T**
   cannot also be specified
#. **Output**: |-O| specifies the SAC output directory, **-n** selects ZNE components, and **-e**
   adds spatial derivatives of displacement;
   finite sources always produce ZNE output

All coordinates share a horizontal origin.
The module selects the appropriate generalized closed-form solution based on the source
and receiver depths. Lamb's problem is of the first kind when both points are on the
free surface, of the second kind when only one point is buried, and of the third kind
when both points are buried.
The horizontal distance must be greater than zero for every source–receiver pair.
When both points are on the free surface, only single-force sources |-F| are supported. For a
surface single-force source with all receivers on the surface, **-e** is ignored.

Displacement is in cm. By default, Z is upward, R is radially outward, and T is 90° clockwise from
R. N and E denote north and east, respectively.

.. include:: explain_dynamic_output.rst_

Use |-D| to set the source time function and |-E| to adjust the record start time. SAC headers
**t0/t1** store the earliest P and S arrivals.
This module uses linear convolution and trims the result to the output time window. The window must
cover the required phases and the convolution tail.


Required Arguments
------------------

.. _-H:

**-H**\ *vp/vs/rho*
    Homogeneous half-space parameters. *vp* and *vs* are in km/s, and *rho* is in g/cm\ :sup:`3`.

.. _-N:

**-N**\ *nt/dt*
    Minimum output sample count *nt* and sampling interval *dt* (s). Recording starts at the origin
    time by default.
    The record is extended automatically for a long source process (including rupture delays). All
    receivers have the same sample count.

.. include:: explain_-S.rst_

.. _-O:

**-O**\ *outdir*
    Output directory name. The directory is created automatically if it does not exist. Existing
    files with the same names are overwritten.


Optional Arguments
------------------

.. _-Ds:

**-Ds**\ *depsrc*
    Point-source depth (km), which may be 0. Required in point-source mode and not allowed with
    |-C|.

.. _-Dr:

**-Dr**\ *deprcv*
    Depth (km) of a single receiver, which may be 0. Not allowed with |-Q| or |-U|.

.. _-R:

**-R**\ *dist*
    Receiver distance (km) from the horizontal origin, which must be positive. Not allowed with |-Q|
    or |-U|.

.. _-A:

**-A**\ *azimuth*
    Receiver azimuth relative to the horizontal origin, in °, with north at 0°. The range is [0,
    360].
    Not allowed with |-Q| or |-U|.

.. include:: explain_-Q.rst_

.. include:: explain_-Ufault.rst_

.. include:: explain_-Cfault.rst_

.. include:: explain_src.rst_

.. include:: explain_-Dtfunc.rst_

.. _-E:

**-E**\ [**p**]\ *t0*\ [/*v0*]
    Set the start time of the output record, rounded to the nearest sample time. The default start
    time is 0:

    * **-E**\ *t0*: start at *t0* (s)
    * **-E**\ *t0/v0*: start at :math:`t_0+d_{\min}/v_0`,
      where :math:`d_{\min}` is the shortest straight-line distance (including depth difference)
      from an active subsource to the current receiver,
      and *v0* is the reference velocity (km/s)
    * **-Ep**\ *t0*: start at the earliest P arrival at the current receiver
      (including rupture delay) plus *t0*, which must be negative

.. include:: explain_-IJ.rst_

.. _-L:

**-L**\ *phases*
    Retain only the specified phase terms. Use comma-separated *P*, *S*, *R*, *PP*, *SS*, *PS*,
    *SP*, and *sPs*.
    Available phases depend on the location of each source–receiver pair: *P/S/R* when both points
    are on the surface;
    *P/S/SP* for a buried source and surface receiver; *P/S/PS* for a surface source and buried
    receiver;
    and *P/S/PP/SS/PS/SP/sPs* when both points are buried.
    Unsupported phases are ignored. If no valid phases remain, all-zero waveforms are output.
    This option does not change the geometric first-arrival markers in the SAC headers.

.. include:: explain_-P.rst_

**-n**
    Set the output components to ZNE instead of the default ZRT. Note that this module uses
    lowercase **-n**.

**-e**
    Also compute spatial derivatives of displacement. A derivative-direction prefix is added before
    the component name in each filename;
    for example, *zN.sac* is the partial derivative of northward displacement with respect to the
    receiver z coordinate.
    ZRT uses **z/r/t** prefixes, with the angular term defined as :math:`r^{-1}\partial_\theta`;
    ZNE uses **z/n/e** prefixes, with z upward. Without time integration or differentiation, the
    derivatives have units of 1.

.. include:: explain_-silent.rst_

.. include:: explain_-h.rst_


Examples
--------

+ :doc:`/Lamb_problem/lamb/lamb`
+ :doc:`/Gallery/ex22/ex22`
