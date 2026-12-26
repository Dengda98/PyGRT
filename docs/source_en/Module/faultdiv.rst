.. include:: common_OPTs.rst_


faultdiv
========

Subdivide finite faults in |sCoulomb| format and optionally assign time functions and rupture delays


Synopsis
--------

**grt faultdiv**
|-F|\ *fault*
|-I|\ *dL/dW*
|-O|\ *outfile*
[ |-R|\ *vel*\ [**+o**\ *along/down*][**+d**\ *degree*] ]
[ |-D|\ *tftype*\ [/*tfparams*][**+d**\ *delay*] ]
[ **-h** ]


Description
-----------

The :doc:`faultdiv` module subdivides rectangular faults in a finite-fault file in |sCoulomb| format into subfaults.
Output uses the same format and can be used directly for synthesis.

Only rectangular records with **Kode=100/200/300** are supported; the original slip components and opening are retained.
Rake/net-slip input is converted to equivalent right-lateral/thrust components.
Point sources with **Kode=400/500** are not accepted. Each input fault is divided uniformly into an integer number of blocks,
ordered first along strike, then down dip.
**All content after the "bot" column in the input file is always ignored**.

When only |-F|, |-I|, and |-O| are specified, each output row contains only 11 numeric columns.
Specifying |-R| or |-D| appends a complete **-D** option to each row,
with a delay equal to the overall offset supplied by |-D| plus the propagation time computed by |-R|.

The file can be used directly by the :doc:`syn` or :doc:`lamb` module. Use **+i0/0** during synthesis to retain the existing subdivision,
and omit the global **-D** to use the time functions on individual rows.


Required Arguments
------------------

.. _-F:

**-F**\ *fault*
    Input finite-fault file in |sCoulomb| format.

.. _-I:

**-I**\ *dL/dW*
    Target subdivision dimensions; both must be positive.
    *dL* is the target along-strike dimension, in km.
    *dW* is the target down-dip dimension along the fault plane, in km.
    The program adjusts *dL/dW* to produce an integer number of uniformly spaced subdivisions.

.. _-O:

**-O**\ *outfile*
    Path to the subdivided output finite-fault file in |sCoulomb| format.


Optional Arguments
------------------

.. _-R:

**-R**\ *vel*\ [**+o**\ *along/down*][**+d**\ *degree*]
    Constant rupture velocity *vel*, in km/s; must be positive.
    Exactly one of **+o** and **+d** must be specified:

    * **+o**\ *along/down*: propagate outward from a local rupture initiation point; the origin is the start of the fault's top edge.
      **The input fault file must contain exactly one fault record in this case**.
      *along* is the distance in the positive strike direction, in km.
      *down* is the down-dip distance along the fault plane, in km.
      The initiation point must lie within the input fault plane.
      A subfault's propagation time is the in-plane distance from its center to the initiation point divided by *vel*.
    * **+d**\ *degree*: a planar front propagates in the specified direction.
      The angle follows a rake-like convention, in the range **−180°–180°**:
      0° is along positive strike, 90° up dip, −90° down dip, and ±180° opposite to strike.
      At time zero, the front touches the upstream boundary of the full fault; propagation time is the projected distance from the front to each center along this direction divided by *vel*.
      Multiple input records are allowed; each fault independently receives a rupture front and propagation times in the same direction.

    Rupture begins propagating at time zero.
    If |-R| is set and |-D| is omitted, the impulsive time function **-Di** is used by default.

.. _-D:

**-D**\ *tftype*\ [/*tfparams*][**+d**\ *delay*]
    Specify the subfault time function using the same syntax as **-D** in the :doc:`syn` module.


Examples
--------

The script below sets delays for planar and point rupture, converts them to fault-plane grids with the :doc:`fault2nc` module,
and plots delay contours with |GMT|.

.. gmtplot::
    :language: bash
    :caption: Delay contours for planar rupture (left) and point rupture (right). The horizontal axis is along strike and the vertical axis is down dip; time is in s.

    # Define a finite fault 20 km along strike and 10 km down dip
    cat > fault.inr <<'EOF'
    #  X-start  Y-start  X-fin  Y-fin  Kode  rake  slip  dip  top  bot
    #  -------  -------  -----  -----  ----  ----  ----  ---  ---  ---
    1  0        0        20     0      100   0     1     90   0    10
    EOF

    # Divide the fault into subfaults and assign a rupture delay to each
    # The planar rupture front propagates at an angle of -30 degrees
    grt faultdiv -Ffault.inr -R3.0+d-30  -I0.5/0.5 -Odelay_plane.inp
    # The point rupture starts at local coordinates (8, 3) km
    grt faultdiv -Ffault.inr -R3.0+o8/3 -I0.5/0.5 -Odelay_point.inp

    # Export selected properties of the regular subfault grid to NetCDF
    grt fault2nc -Fdelay_plane.inp -Odelay_plane.nc
    grt fault2nc -Fdelay_point.inp -Odelay_point.nc

    # Plot the results
    gmt begin delay png
        gmt set FONT_ANNOT_PRIMARY 11p FONT_LABEL 12p FONT_TITLE 14p MAP_FRAME_TYPE plain
        gmt subplot begin 1x2 -Fs10c/5c -M0.8c -R0/20/0/10 -JX10c/-5c
            # Use equal scales for distance along strike (horizontal) and down dip (vertical)
            gmt subplot set 0
            gmt basemap -Bxa5f1+l"Along strike (km)" -Bya2f1+l"Down dip (km)" -BWSen+t"Plane rupture: delay (s)"
            gmt grdcontour "delay_plane.nc?delay" -C0.25 -A0.5+f10p -Gn1 -Wc0.6p,gray40 -Wa1p,black

            # Contour every 0.25 s, label every 0.5 s, and mark the rupture origin with a plus sign
            gmt subplot set 1
            gmt basemap -Bxa5f1+l"Along strike (km)" -Bya2f1+l"Down dip (km)" -BWSen+t"Point rupture: delay (s)"
            gmt grdcontour "delay_point.nc?delay" -C0.25 -A0.5+f10p -Gn1 -Wc0.6p,gray40 -Wa1p,black
            echo "8 3" | gmt plot -S+0.25c -Gred -W0.5p,black
        gmt subplot end
    gmt end
