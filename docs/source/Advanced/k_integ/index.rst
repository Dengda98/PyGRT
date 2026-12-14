:author: 朱邓达
:date: 2025-12-15

波数积分上限和间隔
========================

.. figure:: k_integ.svg
    :align: center

    **PyGRT** 波数积分过程中各阶段使用的方法

动态全波解和静态位移场的计算都需要进行波数积分。
以下介绍积分上限的选取、不同积分方法的用法，以及动态解在大慢度下的核函数计算。

.. toctree::
    :maxdepth: 1

    kmax
    linear_filon
    safim/self_adaptive_filon
    large_p/large_p
