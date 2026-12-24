:author: 朱邓达
:date: 2026-12-22

波数积分的数值计算
========================

.. admonition:: 本页文档示例下载
    :class: tip

    :download:`k-integral.tar.gz` |
    解压后进入示例目录，运行 ``bash run.sh`` 即可复现本页示例。

当把理论层面的积分公式放在数值层面实现时，就会出现各种难题。
以下简单介绍一下 **PyGRT** 对于波数积分的解决方案 (Zhu et al., in preparation)。

自适应采样
------------------------

由 :doc:`/Tutorial/dynamic/gfunc/gfunc` 中的积分表达式可知，
核函数 :math:`F_m(k,\omega)` 与震中距 :math:`r` 无关（静态解同理）。
但震中距越大，Bessel 函数 :math:`J_m(kr)` 随波数 :math:`k` 的振荡越快。
若直接对被积函数采样，即使核函数变化很平缓，也需要随震中距的增大而加密采样，大幅降低计算效率。

为此，**PyGRT** 先对核函数作分段多项式插值，根据插值误差自适应地调整采样间隔，
再针对不同的震中距，分别对插值多项式与 Bessel 函数的乘积积分。
这样，同一频率下的多个震中距就可以共用一组核函数采样点。

采样容差越小，通常采样越密。一般使用默认值即可。以下绘制一个自适应采样的示例。

.. tabs::

    .. group-tab:: CLI

        :doc:`/Module/greenfn` 模块可通过 **-A** 设置采样容差， **-S** 导出核函数。

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN KERNEL
            :end-before: END KERNEL

    .. group-tab:: Python

        调用 :meth:`~pygrt.pymod.PyModel1D.greenfn` 时，可通过 **atol** 设置采样容差，
        **statsidxs** 导出核函数。

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN KERNEL
            :end-before: END KERNEL

.. figure:: sampling.svg
    :align: center
    :width: 95%

    核函数采样点以及采样间隔。可以看到，核函数变化剧烈处采样较密，变化平缓处采样较疏。

积分尾项校正
------------------------

震源和接收点的深度越接近，核函数在大波数处衰减得越慢，
直接截断积分可能引入较大误差。
为此，**PyGRT** 扩展了 |dcm2025p| 的直接收敛法，
对积分尾项进行校正。

大慢度下的数值稳定性
------------------------

以固体层中的上行波为例，:doc:`/Tutorial/dynamic/gfunc/gfunc` 中的垂直波函数
:math:`P_m^-` 和 :math:`SV_m^-` 分别对应 :doc:`位移应力矩阵 </Formula/RT/RT>` 的前两列。
当水平慢度的模 :math:`|k/\omega|` 很大时，:math:`a \approx b \approx k`，:math:`\Omega \approx k^2`，
这两列的主导项完全相同：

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

此时两列趋于线性相关，矩阵逐渐病态，后续运算容易放大舍入误差。
为此， **PyGRT** 在固体层中将 RT 系数的递推基底由垂直波函数 :math:`(P_m^\pm, SV_m^\pm)`
换为单向位移 :math:`(q_m^\pm, w_m^\pm)`，有效提高了大慢度下核函数计算的稳定性。

然而，矩阵病态只是引起数值不稳定的原因之一。即使公式在数学上等价，
不同的运算顺序也可能导致不同程度的精度损失。
因此， **PyGRT** 还对核函数计算中的相关公式作了重排，以减小舍入误差的影响，进一步提高数值稳定性。
