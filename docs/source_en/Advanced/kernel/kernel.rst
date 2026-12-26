Kernel :math:`f-v` spectrum
===========================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`kernel.tar.gz` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

Plotting kernel values at different frequencies and phase velocities as an :math:`f-v`
spectrum [#]_ makes it possible to observe dispersion features.
The :doc:`/Module/kernel` module can directly specify the sampling ranges and intervals
for frequency and phase velocity, avoiding interpolation from wavenumber to phase velocity.

For example, consider a thin-layer model:

.. literalinclude:: mod1
    :language: text 

.. [#] Thanks to Dr. Chaoqiang Xi `@xichaoqiang <https://github.com/xichaoqiang>`_ for the advice.


Kernel files
------------

Use the :doc:`/Module/kernel` module through the :command:`grt` program to compute kernels:

.. literalinclude:: run.sh
    :language: bash 
    :start-after: BEGIN KERNEL
    :end-before: END KERNEL

Each frequency corresponds to a file beginning with **C**, whose first column **c** is the
phase velocity. Multiple frequency results can be read at once with
:func:`pygrt.io.read_kernels_freqs`.

.. note::

    The :doc:`/Module/kernel` module outputs theoretical kernel values, whose amplitudes
    differ from the intermediate integration results saved by the :doc:`/Module/greenfn`
    module with **-S**.

.. note::

    Note that imaginary frequencies are used here. This broadens the highlighted regions
    in the :math:`f-v` spectrum and makes them easier to observe.



Dispersion features
-------------------

+ **Imaginary part**

.. figure:: imag.svg
    :align: center

----------------------------------

+ **Real part**

.. figure:: real.svg
    :align: center


----------------------------------


As shown in the figures, the peaks in the imaginary part of the **kernel** :math:`f-v`
**spectrum are exactly at the dispersion curves**. Although kernels for different source
types have different amplitudes, the dispersion features represented by :math:`q_m，w_m`
are consistent; these correspond to **Rayleigh-wave dispersion**, while :math:`v_m`
corresponds to **Love-wave dispersion**.

Users can also adjust the source and receiver depths to observe changes in energy distribution,
or adjust the phase-velocity range to observe leaky modes. The package provides a convenient
tool for theoretical research.
