Double-couple focal mechanism inversion with CAP
=================================================

.. admonition:: Download the example for this page
    :class: tip

    :download:`gcap.tar.gz` |
    After extracting the archive, enter the example directory and run ``bash run.sh --local``
    to reproduce the example on this page.

Cut and Paste (CAP) is an algorithm for inverting regional seismograms to determine focal mechanisms.
Zhao and Helmberger (1994) split the broadband record at each station into Pnl and surface-wave
segments and allowed different time shifts for the two synthetic segments when fitting the
observations. This makes the inversion less sensitive to travel-time errors caused by
an inaccurate velocity model.
Zhu and Helmberger (1996) used relative amplitudes between phases to further
constrain the source parameters.

In **PyGRT**, the :doc:`/Module/gcap` module applies CAP to determine the double-couple focal
mechanism and scalar seismic moment. It fits three-component observations using dynamic
Green's functions computed by the :doc:`/Module/greenfn` module.

Using the `20 November 2026 earthquake near Pinnacles, California <https://earthquake.usgs.gov/earthquakes/eventpage/nc75468702/executive>`_
as an example, we first compute the Green's function library, then download and preprocess
the observations. Finally, we set the station weights and time windows, configure the
inversion and run it.

Compute the Green's function library
-------------------------------------

This example uses the `GIL7 model <https://escholarship.org/content/qt7d33j4j8/qt7d33j4j8.pdf#page=113>`_ shown below.

.. literalinclude:: gil7
    :language: text

Use the :doc:`/Module/greenfn` module to compute the Green's function library
with a sampling interval of **0.2 s**.
The grid spans source depths of 2–20 km and epicentral distances of 50–200 km,
both in steps of 2 km, with receivers at the surface.

.. literalinclude:: run.sh
    :language: bash
    :start-after: BEGIN GREENFN
    :end-before: END GREENFN
    :dedent: 4

Download and preprocess the observations
-----------------------------------------

Use ObsPy to retrieve the origin time and epicenter from
the US Geological Survey (USGS) and to download instrument responses and three-component
waveforms for 10 broadband stations of the BK network from the
`Northern California Earthquake Data Center (NCEDC) <https://service.ncedc.org/>`_.
The records span 180 s before to 300 s after the origin time.

.. figure:: map.svg
    :align: center
    :width: 60%

    The red dot marks the epicenter and blue triangles mark the 10 BK stations.
    The beachball linked to the epicenter shows the preferred moment tensor (NC) in the USGS catalog.

Check that the records are complete, detrend and taper them, and remove the instrument response
to recover ground velocity (cm/s). The :doc:`/Module/gcap` module requires the Green's function
library and the observations to have the same sampling rate, so resample the records to **5 Hz**.

Rotate the three-component records from ZNE to ZRT.

When saving each station's three-component records in SAC format, you must correctly set
the header fields **B** (record start time), **O** (origin time), **DIST** (epicentral distance in km)
and **AZ** (source-to-station azimuth in degrees).

Station weights and time windows
---------------------------------

The :doc:`/Module/gcap` module uses the weight file to select the stations and waveform
segments for inversion. The complete weight file for the 10 stations is shown below,
with one row per station.

.. literalinclude:: weight.dat
    :language: text

+ **Column 1** gives the station name. It must match the station directory name and the SAC filename prefix.
+ **Columns 2–6** give nonnegative weights for Pnl Z and R, then surface-wave Z, R and T.
  To exclude a noisy transverse surface-wave segment, set **SurfT** to 0 for that station.
+ **Columns 7–8** and **columns 9–10** give the start and end times of the Pnl and
  surface-wave windows, respectively, in seconds relative to the origin time.
  Set either pair to **0 0** for automatic windowing of that wave type.

At all 10 stations, each of the five segments has a weight of 1, and both Pnl and surface waves
use automatic windows.

Configure and run the inversion
--------------------------------

The :doc:`/Module/gcap` module takes a single parameter file, named **config.yaml** here.
This example uses the following configuration.

.. literalinclude:: config.yaml
    :language: yaml

Run the inversion from the command line as follows.

.. literalinclude:: run.sh
    :language: bash
    :start-after: BEGIN GCAP
    :end-before: END GCAP
    :dedent: 4

Inversion results
-------------------------

Use :func:`~pygrt.plot.plot_gcap_depth` to plot the depth-error curve and
:func:`~pygrt.plot.plot_gcap_fit` to compare waveforms at the best depth.

The inferred focal mechanism depends on the Earth model parameters, the weights assigned
to individual waveform segments and the inversion method. Different researchers or agencies
may therefore report different focal mechanisms for the same earthquake. Identifying the
cause of a particular discrepancy requires further comparison of the data, models and
inversion settings used.

.. figure:: depth.svg
    :align: center

    Best-fitting focal mechanism and minimum error at each source depth.

.. figure:: fit.svg
    :align: center
    :width: 100%

    Observed (black) and synthetic (red) waveforms. Labels show the time shift (s)
    and correlation coefficient (%).


References
------------------------

+ Zhao, L. S., and D. V. Helmberger (1994).
  Source estimation from broadband regional seismograms.
  Bulletin of the Seismological Society of America, 84(1), 91–104.
  doi: `10.1785/BSSA0840010091 <https://doi.org/10.1785/BSSA0840010091>`_

+ Zhu, L., and D. V. Helmberger (1996).
  Advancement in source estimation techniques using broadband regional seismograms.
  Bulletin of the Seismological Society of America, 86(5), 1634–1641.
  doi: `10.1785/BSSA0860051634 <https://doi.org/10.1785/BSSA0860051634>`_
