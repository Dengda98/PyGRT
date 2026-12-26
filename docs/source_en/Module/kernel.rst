.. include:: common_OPTs.rst_


kernel
======

Compute kernels at different frequencies and phase velocities using the generalized reflection and transmission coefficient matrix method

Synopsis
--------

**grt kernel**
|-M|\ *model*
|-D|\ *depsrc/deprcv*
|-F|\ *f1/f2/df*\ [**+w**\ *zeta*]
|-C|\ [*cmin/cmax/*]\ *dc*
|-O|\ *outdir*
[ |-B|\ **f|F|r|R|h|H** ]
[ |-P|\ *nthreads* ]
[ **-e** ]
[ **-h** ]


Description
-----------

The :doc:`kernel` module provides a convenient alternative to the **-S** option of the :doc:`greenfn` module.
It computes kernels at directly specified discrete frequencies and phase velocities.
Unlike the **-S** output of the :doc:`greenfn` module, the :doc:`kernel` module outputs theoretical kernels. Output filenames begin with ``C``,
indicating that sampling locations are recorded as phase velocities.
Output files are binary and can be converted to text with the :doc:`ker2asc` module.


Required Arguments
------------------

.. include:: explain_-M.rst_

.. include:: explain_-D.rst_

.. _-F:

**-F**\ *f1/f2/df*\ [**+w**\ *zeta*]
    Frequency range (Hz).

    + *f1* - Minimum frequency; if 0, it automatically advances to the next *df*.
    + *f2* - Maximum frequency.
    + *df* - Frequency interval.

    **+w**\ *zeta* adds a small imaginary part to the frequency, i.e., :math:`\omega \leftarrow \omega - i \omega_I`,
    where :math:`\omega_I = \zeta \cdot \pi \cdot \Delta f`.
    The imaginary frequency broadens kernel peaks near poles for easier visualization [*zeta=20*].

.. _-C:

**-C**\ [*cmin/cmax/*]\ *dc*
    Phase velocity range (km/s).

    + *cmin* - Minimum phase velocity.
    + *cmax* - Maximum phase velocity.
    + *dc*   - Phase velocity interval.
    
    If only **-C**\ *dc* is specified, *cmin* is automatically set to 0.8 times the minimum nonzero model velocity,
    and *cmax* to the maximum model velocity.

.. include:: explain_-O.rst_


Optional Arguments
------------------

.. include:: explain_-Bbound.rst_

.. include:: explain_-P.rst_

**-e**
    Output kernels for the partial derivative of displacement with respect to z instead.

.. include:: explain_-h.rst_


Examples
--------

+ :doc:`/Advanced/kernel/kernel`
