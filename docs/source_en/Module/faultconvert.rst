.. include:: common_OPTs.rst_


faultconvert
============

Convert USGS/WISP dynamic finite faults in PARAM or FSP format to |sCoulomb| format


Synopsis
--------

**grt faultconvert**
|-F|\ **[p|f]/**\ *fault*
|-C|\ *lat/lon*
|-O|\ *file*
[ |-N|\ *index* ]
[ **-h** ]


Description
-----------

The :doc:`faultconvert` module converts USGS/WISP dynamic finite faults in PARAM or FSP format to |sCoulomb| format,
supporting both single- and multi-segment faults. Examples of both formats can be downloaded by selecting an earthquake event on USGS, such as the
`PARAM file <https://earthquake.usgs.gov/product/finite-fault/us6000tkt2_1/us/1787347333870/basic_inversion.param>`_
and `FSP file <https://earthquake.usgs.gov/product/finite-fault/us6000tkt2_1/us/1787347333870/complete_inversion.fsp>`_.

The converted result retains subfault slip and rupture history and can be used for synthesis by the :doc:`syn` or :doc:`lamb` module.

USGS/WISP PARAM data rows store the **first interior point coordinates** of each subfault, which usually differ from its center;
FSP rows store subfault center coordinates. The third boundary point and the last data record in PARAM
give the last and first interior points of the final subfault, respectively.
Halving their latitude, longitude, and depth differences gives the center offset.
This module adds that offset to the first PARAM record to recover the center of the first subfault.

For each fault segment, only the first subfault center is projected; the regular rectangles are then reconstructed using strike, dip, nominal subdivision dimensions, and export order.
Both formats are expanded with the along-strike index varying fastest.


Required Arguments
------------------

.. _-F:

**-F[p|f]/**\ *fault*
    Input fault file; the format must be specified explicitly:

    + **p** - PARAM file, containing the rise and fall durations of the slip rate
    + **f** - FSP file, where the rise and fall durations of the slip rate are combined into a total duration; this module simply divides that duration equally between rise and fall.

.. _-C:

**-C**\ *lat/lon*
    Latitude and longitude of the local coordinate origin, in degrees.
    The latitude range is (−90, 90) and the longitude range is [−180, 180].
    Used to convert geographic coordinates to local Cartesian coordinates.

.. _-O:

**-O**\ *file*
    Output converted |sCoulomb| file.


Optional Arguments
------------------

.. _-N:

**-N**\ *index*
    Convert only the specified fault segment, numbered from 1 in file order; must be a positive integer.
    If omitted, all fault segments are written sequentially to the same output file.


Examples
--------

+ :doc:`/Gallery/ex23/ex23`
