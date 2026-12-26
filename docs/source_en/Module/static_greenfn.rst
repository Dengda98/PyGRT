.. include:: common_OPTs.rst_


static_greenfn
=======================

Compute static Green's functions using the generalized reflection and transmission
coefficient matrix method

Synopsis
--------

**grt static greenfn** 
|-M|\ *model*
( |-D|\ *depsrc/deprcv* | **-Ds**\ *source* **-Dr**\ *receiver* )
|-O|\ *outgrid*
[ |-X|\ *x1/x2/dx* ]
[ |-Y|\ *y1/y2/dy* ]
[ |-R|\ *r1/r2/dr*\|\ *r1,r2,...*\|\ *file* ]
[ |-B|\ **f|F|r|R|h|H** ]
[ |-A|\ *tol* ]
[ |-K|\ [**+k**\ *k0*] ]
[ |-S| ]
[ **-e** ]
[ **-h** ]


Description
-----------

The :doc:`static_greenfn` module computes static Green's functions and saves all results in a single
|NetCDF| file.
The four dimensions are source depth, receiver depth, north coordinate, and east coordinate,
in that order: ``depsrc × deprcv × north × east``. Two-dimensional horizontal coordinates are
retained to support
both |-R| and |-X|/|-Y| input. A single file can therefore store multiple source and receiver
depths,
allowing the :doc:`static_syn` module to synthesize results at individual depths and then combine
them with weights for the target depth.

When building a Green's function library, the usual approach is to specify a
one-dimensional list of epicentral distances with |-R|:

+ With |-R|, epicentral distances are stored as two-dimensional coordinates ``north=0`` and
  ``east=R``,
  allowing the :doc:`static_syn` module to synthesize results at each distance sample and then
  combine them with weights for the target epicentral distance.

Alternatively, |-X| and |-Y| can specify a two-dimensional grid. This is mainly useful for accuracy
tests
or when subsequent synthesis should use that grid directly, avoiding a weighted combination of
results at multiple epicentral distances:

+ |-X| and |-Y| specify a two-dimensional north/east grid.
  The epicentral distance at each node is :math:`r_{ij} = \sqrt{north_i^2 + east_j^2}`.
  Duplicate epicentral distances are removed automatically during computation to reduce the
  workload.

Static Green's functions depend only on epicentral distance, not on the direction of the horizontal
coordinates. With |-X|/|-Y|,
the two-dimensional coordinates store the test grid and allow receiver azimuths to be recovered
during subsequent synthesis. With |-R|,
they are simply a storage convention that keeps the NetCDF file format uniform.

Source and receiver depths can be specified in two ways:

+ **-D**\ *depsrc/deprcv* sets a single source depth and receiver depth
+ **-Ds**\ *source* and **-Dr**\ *receiver* set depth lists and must be used together.
  See **-Ds/-Dr** below for the syntax. Multi-depth results support depth-weighted combinations for
  point-source synthesis and finite-fault synthesis


Required Arguments
------------------

.. include:: explain_-M.rst_

.. include:: explain_-D.rst_

.. include:: explain_-Dmulti.rst_

.. include:: explain_-Ogrid.rst_


Optional Arguments
------------------

.. include:: explain_-XYgrid.rst_

.. include:: explain_-R.rst_

.. include:: explain_-Bbound.rst_
..

  The static solution does not support free boundaries at both the top and bottom (**-BfF**).

.. _-A:

**-A**\ *tol*
    Adaptive sampling tolerance [5e-4]. A smaller tolerance requires more accurate interpolation of
    the kernel functions.

.. _-K:

**-K**\ [**+k**\ *k0*]
    The upper limit of wavenumber integration is

    .. math::

        k_{\max} = \frac{k_0\pi}{h_s}

    where :math:`h_s=\max(|\mathrm{depsrc}-\mathrm{deprcv}|, 0.1)` km.

    + **+k**\ *k0* - Wavenumber upper-limit factor, which must be greater than 0 [50.0].

.. _-S:

**-S**
    Save the kernel functions sampled during wavenumber integration to
    ``stgrtstats/{model}_{depsrc}_{deprcv}/K``.
    Use the :doc:`/Module/ker2asc` module to convert these files to text. This option is ignored in
    multi-depth calculations.
    
    With **-e**, the partial derivatives of the kernel functions with respect to :math:`z` are saved
    instead.

.. include:: explain_-egrn.rst_

.. include:: explain_-h.rst_



Examples
--------

+ :doc:`/Tutorial/static/static_gfunc/static_gfunc`
