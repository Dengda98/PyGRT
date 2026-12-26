.. include:: common_OPTs.rst_


xy2geo
======

Convert local north/east coordinates to latitude/longitude coordinates


Synopsis
--------

**grt xy2geo**
|-G|\ *ingrid* | **-Q**\ *infile*
|-O|\ *outfile*
|-R|\ *lat0/lon0*
[ **-h** ]


Description
-----------

The :doc:`xy2geo` module converts local Cartesian coordinates to geographic coordinates using a local tangent-plane approximation at a reference point.
Input can be a static-solution NetCDF file or a coordinate text file; output is saved to a new file.
The input file is not modified.

The local coordinates **north** and **east** are in km.
|-R| specifies the reference latitude and longitude as *lat0/lon0*, in degrees.
The reference point is written to the output file as new NetCDF global attributes **lat0** and **lon0**.

The module uses a local tangent-plane approximation at the reference latitude:

.. math::

    \mathrm{lat} = \mathrm{lat}_0 + \frac{\mathrm{north}}{R\pi/180}

    \mathrm{lon} = \mathrm{lon}_0 + \frac{\mathrm{east}}{R\cos(\mathrm{lat}_0)\pi/180}

where :math:`R=6371` km.
Output longitudes are normalized to ``[-180, 180)``, so east–west crossings of the longitude boundary are handled correctly even when the reference point is nearby.
Coordinate conversion near the poles is outside the scope of this module.

For the **grid** layout, the **north** dimension and coordinate variable are renamed **lat**,
and the **east** dimension and coordinate variable are renamed **lon**.
For the **points** and finite receiver-fault **faults** layouts, the **point** dimension is retained;
the **faults** layout also retains the **nfault** dimension.
Only the one-dimensional coordinate variables **north(point)** and **east(point)** are renamed **lat(point)** and **lon(point)**.
All other variables, dimensions, attributes, and data are copied to the output file.

With **-Q**, the first two columns of each data line in the input text are interpreted as **north** and **east**,
and subsequent columns are preserved as their original strings.
Blank lines and comment lines beginning with ``#`` are copied unchanged.
A ``# lat0 lon0`` header recording the reference point is prepended to the output file.


Required Arguments
------------------

.. _-G:

**-G**\ *ingrid*
    Input static-solution NetCDF file.
    The file must contain a **layout** global attribute and local coordinate variables **north** and **east**.
    **-G** and **-Q** cannot be used together.

.. _-Q:

**-Q**\ *infile*
    Input coordinate text file.
    Only the first two columns of each data line are read as **north** and **east**, respectively.
    **-G** and **-Q** cannot be used together.

.. _-O:

**-O**\ *outfile*
    Path to the output NetCDF or text file.
    The output file must differ from the input file.

.. _-R:

**-R**\ *lat0/lon0*
    Latitude and longitude of the local coordinate origin, in degrees.
    The latitude range is ``(-90, 90)`` and the longitude range is ``[-180, 180]``.
