.. include:: common_OPTs.rst_


fault2nc
========

Convert regularly arranged shear subfaults in a |sCoulomb| finite-fault file to a fault-plane NetCDF grid


Synopsis
--------

**grt fault2nc**
|-F|\ *fault*
|-O|\ *outfile*
[ **-h** ]


Description
-----------

The :doc:`fault2nc` module accepts only finite-fault files in |sCoulomb| format satisfying the following conditions:

* All records have **Kode=100**; both right-lateral/thrust component and rake/net-slip formats are supported
* All rectangular blocks are coplanar, share the same strike, dip, and dimensions, and form one complete larger rectangle
* Centers are uniformly spaced along strike and down dip, with no missing or duplicate blocks; input rows may be unordered

The output grid dimensions **length** and **width** correspond to the along-strike and down-dip directions, respectively.
Two-dimensional variables are stored as **(width, length)**, with the along-strike index varying fastest.
Coordinate variables of the same names and the **depth** variable record subfault center positions, in km.
Global attributes **strike/dip** record the fault-plane strike and dip (degrees),
**top/bot** record the top and bottom depths of the entire fault plane (km),
and **dL/dW** record the along-strike and down-dip subfault dimensions (km).
The top depth is the minimum of all subfault top depths, and the bottom depth is the maximum of all subfault bottom depths;

Use ``ncdump -h`` to inspect the output |NetCDF| grid file; the result resembles the following:

::

    netcdf delay_plane {
    dimensions:
            width = 20 ;
            length = 40 ;
    variables:
            double width(width) ;
                    width:units = "km" ;
            double length(length) ;
                    length:units = "km" ;
            double north(width, length) ;
                    north:units = "km" ;
            double east(width, length) ;
                    east:units = "km" ;
            double depth(width, length) ;
                    depth:units = "km" ;
            double rake(width, length) ;
                    rake:units = "degree" ;
            double slip(width, length) ;
                    slip:units = "m" ;
            double delay(width, length) ;
                    delay:units = "s" ;

    // global attributes:
                    :strike = 90. ;
                    :dip = 90. ;
                    :top = 1. ;
                    :bot = 21. ;
                    :dL = 5. ;
                    :dW = 1. ;
    }


Required Arguments
------------------

.. _-F:

**-F**\ *fault*
    Input finite-fault file in |sCoulomb| format.
    Validation failure produces an error and no output.

.. _-O:

**-O**\ *outfile*
    Output |NetCDF| file; must differ from the input file.


Examples
--------

See the example for the :doc:`faultdiv` module.
