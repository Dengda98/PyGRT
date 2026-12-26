.. include:: common_OPTs.rst_


lamb3
==============

Solve Lamb's problem of the third kind using generalized closed-form solutions

Synopsis
--------

**grt lamb3**
|-P|\ *nu*
|-T|\ *t1/t2/dt*
|-R|\ *dist*
|-D|\ *depsrc/deprcv*
|-A|\ *azimuth*
[ |-L|\ *phases* ]
[ |-S|\ [*+s<source-path>*][*+r<receiver-path>*][*+m<mixed-path>*] ]
[ **-h** ]


Description
-----------

In Lamb's problem of the third kind, both the source and the receiver lie
inside the half-space.
The theory implemented in the :doc:`lamb3` module follows Chapter 8 of 《地震学中的 Lamb 问题（下）》.
Results are dimensionless displacements convolved with a step function and written to standard
output. The first column is dimensionless time,
followed by the 9 :math:`G_{ij}` components in row-major order. Each derivative file specified by
**-S** also begins with
dimensionless time, followed by 27 first-derivative or 81 second-order mixed-derivative components
in row-major order.
First derivatives at the source are ordered as :math:`k',i,j`, first derivatives at the receiver as
:math:`k,i,j`,
and second-order mixed derivatives as :math:`k,k',i,j`.
Second-order mixed derivatives are obtained inside the closed-form solution by differentiating the
corresponding time-integral terms twice in succession. The output is already the final result.

To obtain the solution in physical units, use:

.. math::

   G^H=\frac{\bar{G}^H}{\pi^2\mu r},\qquad
   G^H_{,k'}=\frac{\bar{G}^H_{,k'}}{\pi^2\mu r^2},\qquad
   G^H_{,k}=\frac{\bar{G}^H_{,k}}{\pi^2\mu r^2},\qquad
   G^H_{,k,k'}=\frac{\bar{G}^H_{,k,k'}}{\pi^2\mu r^3}

where :math:`r` is the source–receiver distance and :math:`\mu` is the shear modulus.

Required Arguments
------------------

.. _-P:

**-P**\ *nu*
    Poisson's ratio *nu* of the half-space, which must be in (0, 0.5). If *nu* is less than
    :math:`10^{-3}` away from either boundary, a numerical stability warning is issued and the
    calculation is likely to fail

.. _-T:

**-T**\ *t1/t2/dt*
    Dimensionless time series :math:`\bar{t}`. The start time *t1*, end time *t2*, and time interval
    *dt*
    are all in units of :math:`\bar{t}`.
    :math:`\bar{t} = \dfrac{t}{T_S} = \dfrac{t}{r/\beta} = \dfrac{\beta t}{r}`, where
    :math:`T_S = \dfrac{r}{\beta}` is the S-wave travel-time scale,
    :math:`r` is the straight-line source–receiver distance, and :math:`\beta` is the S-wave
    velocity.

.. _-R:

**-R**\ *dist*
    Horizontal epicentral distance from the source to the receiver.
    If :math:`R/r'\leq 10^{-2}`, a numerical stability warning is issued and the calculation is
    likely to fail, where
    :math:`r'=\sqrt{R^2+(\mathit{depsrc}+\mathit{deprcv})^2}`.

.. _-D:

**-D**\ *depsrc/deprcv*
    Specify source and observation-point depths together as *depsrc/deprcv*. Both must be strictly
    positive. If the ratio of either
    depth to the straight-line distance :math:`r` between the two points is less than or equal to
    :math:`10^{-3}`,
    a numerical stability warning is issued because the point is close to the free surface, and the
    calculation is likely to fail.

.. _-A:

**-A**\ *azimuth*
    Azimuth in degrees, in the range [0, 360]

Optional Arguments
------------------

.. _-L:

**-L**\ *phases*
    Retain only the specified phase terms. *phases* is a comma-separated list of *P*, *S*, *PP*,
    *SS*, *PS*,
    *SP*, and *sPs*. *P* and *S* are the direct
    P and S waves, respectively; *PP*, *SS*, *PS*, and *SP* are free-surface reflected or converted
    waves;
    *sPs* is the head wave.

.. _-S:

**-S**\ [*+s<source-path>*][*+r<receiver-path>*][*+m<mixed-path>*]
    Specify output paths for the following quantities:
    at least one modifier is required, and multiple modifiers may be combined.

    + *+s<source-path>* - First derivatives with respect to source coordinates
    + *+r<receiver-path>* - First derivatives with respect to receiver coordinates
    + *+m<mixed-path>* - Second-order mixed derivatives with respect to receiver and source
      coordinates

References
--------------

+ Feng, X., Zhang, H., 2021. Exact closed-form solutions for lamb’s problem—III: the case for buried source and receiver. Geophys. J. Int. 224, 517–532. https://doi.org/10.1093/gji/ggaa485
+ 张海明，冯禧，2024. 地震学中的Lamb问题（下）[M]. 北京：科学出版社.


Examples
--------

+ :doc:`/Lamb_problem/lamb3/lamb3`
