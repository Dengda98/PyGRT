.. include:: common_OPTs.rst_


lamb2
==============

Solve Lamb's problem of the second kind using generalized closed-form solutions

Synopsis
--------

**grt lamb2**
|-P|\ *nu*
|-T|\ *t1/t2/dt*
|-R|\ *dist*
( **-Ds**\ *depsrc* | **-Dr**\ *deprcv* )
|-A|\ *azimuth*
[ |-L|\ *phases* ]
[ |-S|\ [*+s<source-path>*][*+r<receiver-path>*][*+m<mixed-path>*] ]
[ **-h** ]


Description
-----------

In Lamb's problem of the second kind, one of the two points (source or receiver)
lies on the free surface and the other is buried.
**-Ds** specifies a buried source (surface receiver), while **-Dr** specifies a buried receiver
(surface source);
only one may be specified. Results for a surface source and buried receiver are obtained from the
buried-source closed-form solution by reciprocity.
The theory implemented in the :doc:`lamb2` module follows Chapter 7 of 《地震学中的 Lamb 问题（下）》.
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
    calculation is likely to fail.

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
    If :math:`R/r\leq 10^{-3}`, a numerical stability warning is issued and the calculation is
    likely to fail.


**-Ds**\ *depsrc*
    Source depth *depsrc*, which must be strictly positive. The receiver is on the surface.
    Mutually exclusive with **-Dr**. If :math:`\mathit{depsrc}/r \leq 10^{-3}`,
    a numerical stability warning is issued because the buried point is close to the free surface,
    and the calculation is likely to fail.


**-Dr**\ *deprcv*
    Receiver depth *deprcv*, which must be strictly positive. The source is on the surface.
    Mutually exclusive with **-Ds**. If :math:`\mathit{deprcv}/r \leq 10^{-3}`,
    a numerical stability warning is issued because the buried point is close to the free surface,
    and the calculation is likely to fail.
    This case is obtained from the buried-source closed-form solution by reciprocity.

.. _-A:

**-A**\ *azimuth*
    Azimuth in degrees, from the source toward the observation point, in the range [0, 360]

Optional Arguments
------------------

.. _-L:

**-L**\ *phases*
    Retain only the specified phase terms. *phases* is a comma-separated list of *P*, *S*, *SP*, and
    *PS*.
    *SP* is valid for a buried source and surface receiver; *PS* is valid for a surface source and
    buried receiver.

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

+ Feng, X., Zhang, H., 2018. Exact closed-form solutions for lamb’s problem. Geophys. J. Int. 214, 444–459. https://doi.org/10.1093/gji/ggy131
+ 张海明，冯禧，2024. 地震学中的Lamb问题（下）[M]. 北京：科学出版社.


Examples
--------

+ :doc:`/Lamb_problem/lamb2/lamb2`
