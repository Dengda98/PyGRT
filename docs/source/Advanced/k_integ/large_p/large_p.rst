:author: 朱邓达
:date: 2026-12-13

大慢度近似下的核函数计算
========================

水平慢度增大时的数值误差
----------------------------

设水平波数为 :math:`k`，频率为 :math:`f`，时窗长度为 :math:`T`，
虚频率系数为 :math:`\zeta`。计算时使用的复角频率和水平慢度分别为

.. math::

    \omega = \omega_R - i\omega_I, \qquad
    \omega_R = 2\pi f, \qquad \omega_I = \frac{\zeta\pi}{T}, \qquad
    p = \frac{k}{\omega}.

波数增大或频率降低时，:math:`|p|` 增大。特别是在零频格点，
:math:`|p|=kT/(\zeta\pi)`，时窗越长，慢度越大。

设某层的 P 波和 S 波速度分别为 :math:`V_P` 和 :math:`V_S`。
大慢度下，P 波和 SV 波的垂向衰减因子

.. math::

    \sqrt{k^2-\omega^2/V_P^2}, \qquad \sqrt{k^2-\omega^2/V_S^2}

都接近 :math:`k`。两种波对位移的贡献相消时，计算结果容易损失有效数字，
使核函数出现毛刺，进而引起时域波形漂移。

用静态核函数估计动态核函数
------------------------------

在较大慢度处，惯性项的影响较小，可以对 P-SV 波的位移核函数 :math:`q_m` 和 :math:`w_m` 进行近似处理。
记其中任一核函数的动态解为 :math:`G(k,\omega)`。固定波数和目标角频率 :math:`\omega` 下各层的复弹性模量，
让惯性项趋于零，得到静态核函数 :math:`G_0(k)`。在静态极限附近作渐近展开，

.. math::

    G(k,\omega) = G_0(k) + A(k)\,\omega^2 + O(\omega^4).

为估计系数 :math:`A(k)`，选取一个模较大的辅助角频率 :math:`\omega_0`，
使慢度减小到可以稳定计算的范围。用此时的动态解估计惯性修正，得到

.. math::

    G(k,\omega) \approx G_0(k)
    + \left(\frac{\omega}{\omega_0}\right)^2
    \left[G(k,\omega_0)-G_0(k)\right].

随着慢度增大，程序从直接计算的动态解平滑过渡到近似解。核函数对深度的偏导也按相同方式处理。
SH 波的核函数 :math:`v_m` 始终在目标角频率下直接计算。

长时窗计算结果
------------------

以 :download:`MILROW 模型 <run/milrow>` 为例，震源深度为 10 km，
台站位于地表，震中距为 5000 km。取 5000 s 的时窗，保存前六个频点的核函数。

.. literalinclude:: run/run.sh
    :language: bash
    :start-after: BEGIN 1
    :end-before: END 1

.. figure:: run/kernels.svg
    :align: center
    :width: 100%

    垂直走滑断层的核函数 :math:`q_2` （**-S** 保存的 *SS_q* 原始值）。
    实线和虚线分别表示实部和虚部，浅蓝色为过渡区。曲线在过渡区两端平滑衔接。

.. figure:: run/grn.svg
    :align: center
    :width: 100%

    对应的径向格林函数（SSR）。补偿虚频率后，波形尾部未见明显漂移。

:download:`下载绘图脚本 <run/run.py>`。
