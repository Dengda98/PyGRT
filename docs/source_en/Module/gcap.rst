.. include:: common_OPTs.rst_

gcap
=================

Invert regional seismograms for a double-couple focal mechanism and scalar seismic moment
using the Cut and Paste (CAP) algorithm

Synopsis
-----------

**grt gcap** *config.yaml* | |-T| | **-h**

Description
-----------

Cut and Paste (CAP) is an algorithm for inverting regional seismograms to determine focal mechanisms.
It splits each seismogram into Pnl and surface-wave segments and allows different time shifts
for the two synthetic segments when fitting the observations (Zhao and Helmberger, 1994).
It also uses relative amplitudes between phases to constrain source parameters
(Zhu and Helmberger, 1996).

The :doc:`gcap` module takes three-component ZRT observations and a dynamic Green's function
library computed by the :doc:`greenfn` module as input. Assuming a double-couple source,
it searches for the best strike, dip and rake at each trial depth and solves for the
scalar seismic moment.

.. _config.yaml:

*config.yaml*
    YAML configuration file. Keep all the keys in the template.
    Relative paths are resolved from the directory containing the configuration file.

Optional Arguments
------------------

.. _-T:

**-T**
    Print the annotated default configuration to standard output.

.. include:: explain_-h.rst_

Example
-----------

Export the template, edit **config.yaml** for your data, then run the inversion.

.. code-block:: bash

    grt gcap -T > config.yaml
    grt gcap config.yaml

For a complete example, see :doc:`/Advanced/gcap/gcap`.

Output
-------------------------

In the output directory, **depths.dat** lists the best solution at each depth.
The row with **best** set to 1 has the lowest error across all trial depths.
**segments.dat** reports the time shift, correlation coefficient and error contribution
of each segment. At a given depth, these contributions sum to **error** in **depths.dat**.

Error function
---------------------

**error** is the ratio of weighted residual energy to weighted observed energy
over all segments used in the fit,

.. math::

    E = \frac{\displaystyle\sum_i W_i \sum_n \bigl[d_i(n)-s_i(n-k_i)\bigr]^2}
             {\displaystyle\sum_i W_i \sum_n d_i(n)^2} .

Here :math:`n` is the sample index. For segment :math:`i`, :math:`d_i` and :math:`s_i` are
the observed and synthetic waveforms,
:math:`W_i` is the effective weight, and :math:`k_i` is the shift in samples.
A positive shift delays the synthetic. Both waveforms are zero outside their windows,
so synthetic samples shifted out of the observation window still contribute to the residual.

Smaller :math:`E` indicates a better fit. A perfect fit gives :math:`E=0`.
The variance reduction is :math:`\mathrm{VR}=(1-E)\times 100\%`.

Default configuration
---------------------

Each parameter has a comment explaining its use.

.. literalinclude:: ../../../pygrt/C_extension/src/tools/gcap/config.yaml
    :language: yaml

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
