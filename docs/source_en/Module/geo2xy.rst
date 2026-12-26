.. include:: common_OPTs.rst_


geo2xy
======

Convert latitude/longitude coordinates to local north/east coordinates


Synopsis
--------

**grt geo2xy**
|-G|\ *ingrid* | **-Q**\ *infile*
|-O|\ *outfile*
|-R|\ *lat0/lon0*
[ **-h** ]


Description
-----------

The :doc:`geo2xy` module converts geographic coordinates to local Cartesian coordinates using a local tangent-plane approximation at a reference point.
Input can be a NetCDF file containing geographic coordinates or a coordinate text file; output is saved to a new file.
The input file is not modified.

The input geographic coordinates **lat** and **lon** are in degrees.
The output local coordinates **north** and **east** are in km.
|-R| specifies the reference latitude and longitude as *lat0/lon0*, in degrees.
The reference point is written to the output file as new NetCDF global attributes **lat0** and **lon0**.

The inverse transformation is:

.. math::

    \mathrm{north} = (\mathrm{lat}-\mathrm{lat}_0)R\pi/180

    \mathrm{east} = \operatorname{wrap}(\mathrm{lon}-\mathrm{lon}_0)R\cos(\mathrm{lat}_0)\pi/180

where :math:`R=6371` km and :math:`\operatorname{wrap}` normalizes the longitude difference to ``[-180, 180)``.
Thus, when the reference point is near the longitude boundary, longitudes crossing ``-180/180`` still produce correct local east coordinates.
Coordinate conversion near the poles is outside the scope of this module.

For the **grid** layout, the **lat** dimension and coordinate variable are renamed **north**,
and the **lon** dimension and coordinate variable are renamed **east**.
For the **points** and finite receiver-fault **faults** layouts, the **point** dimension is retained;
the **faults** layout also retains the **nfault** dimension.
Only the one-dimensional coordinate variables **lat(point)** and **lon(point)** are renamed **north(point)** and **east(point)**.
All other variables, dimensions, attributes, and data are copied to the output file.

With **-Q**, the first two columns of each data line in the input text are interpreted as **lat** and **lon**,
and subsequent columns are preserved as their original strings.
A ``# lat0 lon0`` header recording the reference latitude and longitude is prepended to the output file.

Required Arguments
------------------

.. _-G:

**-G**\ *ingrid*
    Input NetCDF file containing geographic coordinates.
    The file must contain a **layout** global attribute and geographic coordinate variables **lat** and **lon**.
    **-G** and **-Q** cannot be used together.

.. _-Q:

**-Q**\ *infile*
    Input coordinate text file.
    Only the first two columns of each data line are read as **lat** and **lon**, respectively.
    **-G** and **-Q** cannot be used together.

.. _-O:

**-O**\ *outfile*
    Path to the output NetCDF or text file.
    The output file must differ from the input file.

.. _-R:

**-R**\ *lat0/lon0*
    Latitude and longitude of the local coordinate origin, in degrees.
    The latitude range is ``(-90, 90)`` and the longitude range is ``[-180, 180]``.
