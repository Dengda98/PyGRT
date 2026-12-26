.. include:: common_OPTs.rst_


syn
===

Synthesize three-component displacement (and its spatial derivatives) from dynamic Green's functions for a specified focal mechanism

Synopsis
--------

**grt syn** (point source)
|-G|\ *grndir*
|-S|\ [**u**]\ *scale*
|-O|\ *outdir*
[ **-Ds**\ *depsrc* ]
( [ |-R|\ *dist* ] |-A|\ *azimuth* [ **-Dr**\ *deprcv* ] | |-Q|\ *file* | |-U|\ *faultparam* )
[ |-F|\ *fn/fe/fz* | |-M|\ *strike/dip[/rake]* | |-T|\ *Mxx/Mxy/Mxz/Myy/Myz/Mzz* ]
[ |-D|\ *tftype*\ [/*tfparams*][**+d**\ *delay*] ]
[ |-I|\ *odr* ] [ |-J|\ *odr* ] [ |-N| ] [ **-e** ] [ **-s** ]
[ **-i**\ *0|1* ] [ |-P|\ *nthreads* ] [ **-h** ]

**grt syn** (finite fault)
|-G|\ *grndir*
|-C|\ *faultparam*
|-O|\ *outdir*
( [ |-R|\ *dist* ] |-A|\ *azimuth* [ **-Dr**\ *deprcv* ] | |-Q|\ *file* | |-U|\ *faultparam* )
[ |-D|\ *tftype*\ [/*tfparams*][**+d**\ *delay*] ]
[ |-I|\ *odr* ] [ |-J|\ *odr* ] [ **-e** ] [ **-s** ]
[ **-i**\ *0|1* ] [ |-P|\ *nthreads* ] [ **-h** ]


Description
-----------

The :doc:`syn` module requires the following five types of information:

#. **Green's function input**: |-G| specifies the library root directory or a single node subdirectory output by the :doc:`greenfn` module
#. **Source location**: a point source lies at the horizontal origin, with its depth set by **-Ds**; a finite source reads a fault file with |-C|
#. **Receiver location**: choose one of three methods: **-R/-A/-Dr** for a single receiver, |-Q| for an arbitrary point list,
   or |-U| for a finite receiver fault
#. **Focal mechanism and strength**: for a point source, |-S| sets the strength and |-M|, |-F|, or |-T| optionally sets the mechanism; the default is an explosion source;
   for a finite source, |-C| supplies location, mechanism, and strength, and **-Ds/-S/-M/-F/-T** cannot be set
#. **Output**: |-O| specifies the SAC output directory, |-N| selects ZNE components, and **-e** adds spatial derivatives of displacement;
   finite sources always produce ZNE output

When supplying a library root directory, **-Ds/-Dr/-R** may be omitted if the corresponding library dimension contains only one value.
For a single node subdirectory, source depth, receiver depth, and epicentral distance are already fixed; only |-A| and the focal mechanism are needed.
Finite sources and receiver files require the library root directory. All coordinates share one horizontal origin,
and source/receiver depths and source–receiver epicentral distances must lie within the library ranges. Linear interpolation is the default; **-i0** selects nearest-neighbor lookup.

By default, impulsive displacement is synthesized in cm; |-D| specifies a source time function.
Z is vertically upward, R is radially outward, T is 90° clockwise from R, and N and E point north and east, respectively.

.. include:: explain_dynamic_output.rst_



Required Arguments
------------------

.. _-G:

**-G**\ *grndir*
    Library root directory or a single node subdirectory output by the :doc:`greenfn` module.
    The library root must contain all depth/distance combinations for one model and the original model file.
    All nodes must have identical sample counts, sampling intervals, and imaginary frequencies; see :doc:`/Tutorial/dynamic/dynlib/dynlib`.
    Each node must store a valid first P arrival in the SAC header *t0*; all nodes are checked when the library is read.
    The origin time *o* in the SAC header must be 0, serving as the reference for waveform start times and phase arrivals.
    With |-C|, the library root must contain at least two nodes; single-node libraries do not support finite-fault sources.
    Spatial derivatives of displacement also require the **z/r** derivative files for the elementary source types used.

.. include:: explain_-S.rst_

.. include:: explain_-O.rst_


Optional Arguments
------------------

.. _syn-dynamic-depth:

.. _-Ds:

**-Ds**\ *depsrc*
    Source depth (km) for a point source. Required if the library contains multiple source depths.
    Cannot be set when a node subdirectory is supplied or |-C| is used.

.. _-Dr:

**-Dr**\ *deprcv*
    Depth (km) of a single receiver. Required if the library contains multiple receiver depths.
    Cannot be set when a node subdirectory is supplied or |-Q| or |-U| is used.

.. _-R:

**-R**\ *dist*
    Receiver distance (km) from the horizontal origin. Required if the library contains multiple epicentral distances.
    Cannot be set when a node subdirectory is supplied or |-Q| or |-U| is used.

.. _-A:

**-A**\ *azimuth*
    Receiver azimuth relative to the horizontal origin, in °, with north at 0°.
    Required in single-receiver mode; cannot be combined with |-Q| or |-U|.
    The range is [0, 360]°; an azimuth of 0° is used when the source–receiver epicentral distance is zero.

.. include:: explain_-Q.rst_

.. include:: explain_-Ufault.rst_

.. include:: explain_-Cfault.rst_

.. include:: explain_src.rst_

.. include:: explain_-Dtfunc.rst_

.. include:: explain_-IJ.rst_

.. include:: explain_rot2ZNE.rst_

.. include:: explain_-esyn.rst_

.. include:: explain_-silent.rst_

**-i**\ *0|1*
    Lookup method in library-root mode: 1 for linear interpolation (default), 0 for nearest neighbor.
    Linear interpolation first computes the first P arrival for the actual source depth, receiver depth, and epicentral distance,
    aligns the first P arrivals of the waveforms synthesized at the corner nodes to that time, then sums them with spatial weights.
    Has no effect when a single node subdirectory is supplied.

.. include:: explain_-P.rst_

.. include:: explain_-h.rst_


Examples
--------

+ :doc:`/Tutorial/dynamic/syn/syn`
+ :doc:`/Gallery/ex24/ex24`
