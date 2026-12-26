.. include:: common_OPTs.rst_


lamb1
==============

Solve Lamb's problem of the first kind using generalized closed-form solutions

Synopsis
--------

**grt lamb1**
|-P|\ *nu*
|-T|\ *t1/t2/dt*
|-A|\ *azimuth*
[ |-C|\ *cbar* ]
[ |-L|\ *phases* ]
[ **-h** ]


Description
-----------

In Lamb's problem of the first kind, both the source and the receiver lie on the free
surface of a half-space. The goal is to determine the displacement at the receiver.
The stationary-source and moving-source implementations in the :doc:`lamb1` module follow the
generalized closed-form solutions in Chapters 6 and 9, respectively, of 《地震学中的 Lamb 问题（下）》.
Without **-C**, stationary-source results are dimensionless displacements convolved with a step
function. The first column of standard output is dimensionless time,
followed by the 9 :math:`G_{ij}` components in row-major order. Specifying **-C<cbar>** enables a
moving, vertically downward point-force source;
standard output then contains only dimensionless time and three dimensionless displacements
:math:`\bar{u}_1`, :math:`\bar{u}_2`,
and :math:`\bar{u}_3`, without convolution with a step function.

To obtain the solution in physical units, use:

.. math::

   G^H = \frac{\bar{G}^H}{\pi^2\mu r}

where :math:`r` is the source–receiver distance and :math:`\mu` is the shear modulus. The three
moving-source displacement components use
the same normalization.

Required Arguments
------------------

.. _-P:

**-P**\ *nu*
    Poisson's ratio *nu* of the half-space, which must be in (0, 0.5).

.. _-T:

**-T**\ *t1/t2/dt*
    Dimensionless time series :math:`\bar{t}`. The start time *t1*, end time *t2*, and time interval
    *dt*
    are all in units of :math:`\bar{t}`.
    :math:`\bar{t} = \dfrac{t}{T_S} = \dfrac{t}{r/\beta} = \dfrac{\beta t}{r}`, where
    :math:`T_S = \dfrac{r}{\beta}` is the S-wave travel-time scale,
    :math:`r` is the straight-line source–receiver distance, and :math:`\beta` is the S-wave
    velocity.

.. _-A:

**-A**\ *azimuth*
    Azimuth in degrees.

Optional Arguments
------------------

.. _-C:

**-C**\ *cbar*
    Specify the dimensionless velocity :math:`\bar{c}` of a vertically downward point-force source
    moving at constant velocity along the positive :math:`x_1` direction:
    :math:`c/\beta`, where :math:`c` is the physical velocity and :math:`\beta` is the S-wave
    velocity.
    The required range is :math:`0 < c/\beta < v_R/\beta`, where :math:`v_R` is the Rayleigh-wave
    velocity.
    The station must not lie on the :math:`x_1` axis. This mode outputs only time and three
    displacement components;

.. _-L:

**-L**\ *phases*
    Retain only the specified phase terms in stationary-source mode. *phases* is a comma-separated
    list of *P*, *S*, and *R*.
    Phase decomposition is not used in moving-source mode. Invalid and duplicate phase names produce
    warnings; each duplicate is recorded only once.
    If no valid phases remain after invalid names are removed, a warning is issued and all-zero
    waveforms are output.

References
--------------

+ Feng, X., Zhang, H., 2018. Exact closed-form solutions for lamb’s problem. Geophys. J. Int. 214, 444–459. https://doi.org/10.1093/gji/ggy131
+ Feng, X., Zhang, H., 2020. Exact closed-form solutions for Lamb’s problem—II: a moving
  point load. *Geophys. J. Int.* 223, 1446–1459. https://doi.org/10.1093/gji/ggaa380
+ 张海明，冯禧，2024. 地震学中的Lamb问题（下）[M]. 北京：科学出版社.


Examples
--------

+ :doc:`/Lamb_problem/lamb1/lamb1`
