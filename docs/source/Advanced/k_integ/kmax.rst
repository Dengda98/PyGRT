:author: 朱邓达
:date: 2025-04-24

控制波数积分上限
======================

离散波数法的采样点为 :math:`k_j=j\Delta k`，其中 :math:`\Delta k=2\pi/L`。
特征长度 :math:`L` 默认根据 :doc:`/Tutorial/dynamic/gfunc/gfunc` 中的约束条件自动确定。

程序首先根据经验公式确定波数积分搜索区间的上界 :math:`k_{\text{max,ref}}` 。对动态全波解，

.. math:: 

    k_{\text{max,ref}} = \sqrt{\left(k_0 \cdot \dfrac{\pi}{h_s}\right)^2 + \left(s \cdot \dfrac{\omega}{v_{\text{min}}}\right)^2}

其中 

+ :math:`k_0` 为零频项的系数，默认为 50。
+ :math:`h_s=\max(|z_s-z_r|,0.1)` km，其中 :math:`z_s` 和 :math:`z_r` 分别为震源和场点深度。
+ :math:`\omega` 为角频率。
+ :math:`v_{\text{min}}` 为参考最小速度，默认取模型中的最小速度，下限为 0.1 km/s。
+ :math:`s` 为放大系数（``ampk``），默认为 2.0。

对静态解，:math:`k_{\text{max,ref}} = k_0 \cdot \pi / h_s` 。

程序根据核函数的振幅确定实际积分上限 :math:`k_{\rm max}` 。
通常判断核函数是否已衰减到接近零或者同深度情况下核函数是否衰减到常数。
