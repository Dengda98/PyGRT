Numerical computation of wavenumber integrals
=============================================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`k-integral.tar.gz` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

When theoretical integral formulas are implemented numerically, various difficulties arise.
This page briefly introduces **PyGRT**'s solutions for wavenumber integration
(Zhu et al., in preparation).

Adaptive sampling
-----------------

The integral expression in :doc:`/Tutorial/dynamic/gfunc/gfunc` shows that the kernel
:math:`F_m(k,\omega)` is independent of epicentral distance :math:`r` (and likewise for
the static solution). However, as epicentral distance increases, the Bessel function
:math:`J_m(kr)` oscillates more rapidly with wavenumber :math:`k`.
Directly sampling the integrand would therefore require denser sampling as epicentral
distance increases, even when the kernel varies smoothly, greatly reducing efficiency.

To address this, **PyGRT** first performs piecewise-polynomial interpolation of the kernel
and adaptively adjusts the sampling interval according to interpolation error. It then
integrates the product of the interpolation polynomial and the Bessel function separately
for each epicentral distance. Thus, multiple epicentral distances at the same frequency can
share one set of kernel sampling points.

Smaller sampling tolerances generally produce denser sampling. The default value is usually
sufficient. The following shows an example of adaptive sampling.

.. tabs::

    .. group-tab:: CLI

        The :doc:`/Module/greenfn` module uses **-A** to set the sampling tolerance and
        **-S** to export kernels.

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN KERNEL
            :end-before: END KERNEL

    .. group-tab:: Python

        When calling :meth:`~pygrt.pymod.PyModel1D.greenfn`, set the sampling tolerance
        with **atol** and export kernels with **statsidxs**.

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN KERNEL
            :end-before: END KERNEL

.. figure:: sampling.svg
    :align: center
    :width: 95%

    Kernel sampling points and sampling intervals. Sampling is denser where the kernel varies rapidly and sparser where it varies smoothly.

Correction for the tail of the integral
---------------------------------------

The closer the source and receiver depths, the more slowly the kernel decays at large
wavenumbers; directly truncating the integral may therefore introduce substantial error.
To address this, **PyGRT** extends the direct convergence method of |dcm2025p| to correct
the integral tail.

Numerical stability at large slowness
-------------------------------------

Consider an upgoing wave in a solid layer. The vertical wave functions :math:`P_m^-` and
:math:`SV_m^-` in :doc:`/Tutorial/dynamic/gfunc/gfunc` correspond to the first two columns
of the displacement-stress matrix (see :doc:`/Formula/RT/RT`). When the magnitude of horizontal
slowness :math:`|k/\omega|` is large, :math:`a \approx b \approx k` and
:math:`\Omega \approx k^2`, so the dominant terms in these two columns are identical:

.. math::

    \begin{bmatrix}
        k           & b           \\
        a           & k           \\
        2\mu\Omega  & 2\mu k b    \\
        2\mu k a    & 2\mu\Omega
    \end{bmatrix}
    \approx
    \begin{bmatrix}
        k        & k        \\
        k        & k        \\
        2\mu k^2 & 2\mu k^2 \\
        2\mu k^2 & 2\mu k^2
    \end{bmatrix}.

The two columns then become nearly linearly dependent, making the matrix increasingly
ill-conditioned and causing subsequent operations to amplify round-off errors.
Therefore, **PyGRT** replaces the recursive basis of RT coefficients in solid layers from
the vertical wave functions :math:`(P_m^\pm, SV_m^\pm)` with one-way displacements
:math:`(q_m^\pm, w_m^\pm)`, substantially improving kernel stability at large slowness.

However, matrix ill-conditioning is only one cause of numerical instability. Even when
formulas are mathematically equivalent, different operation orders can result in different
levels of precision loss. Therefore, **PyGRT** also rearranges relevant formulas in kernel
calculations to reduce the impact of round-off error and further improve numerical stability.
