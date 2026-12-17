:author: 朱邓达
:date: 2025-12-15

直接收敛法（Direct Convergence Method, DCM）
==========================================================

震源与场点深度接近时，核函数在大波数处衰减很慢。下图以半空间模型为例，
场点位于地表，震源深度从 0 到 0.4 km。可以看到，在 5 Hz 时，震源越浅，核函数衰减越慢。

下载 :download:`计算脚本 <run_dcm/run.sh>` 和 :download:`绘图脚本 <run_dcm/plot_depth_kernel.py>` 。

.. figure:: run_dcm/deep_shallow_kernel.svg
    :align: center

    归一化到 [-1e8, 1e8] 范围内，使用对称对数轴

直接收敛法 (|dcm2025|) 将缓慢衰减的部分提取出来，单独计算其积分。
以力偶源的动态位移为例，记积分上限为 :math:`K`，在大波数处取 :math:`F(k)\simeq C+B/k^2`，则

.. math::

    \begin{aligned}
    \int_0^\infty F(k)J_m(kr)k\,\mathrm{d}k
    \simeq {} & \int_0^K [F(k)-F(K)]J_m(kr)k\,\mathrm{d}k \\
    & + F(K)\int_0^\infty J_m(kr)k\,\mathrm{d}k \\
    & + B\int_K^\infty \left(\frac{1}{k^2}-\frac{1}{K^2}\right)J_m(kr)k\,\mathrm{d}k.
    \end{aligned}

校正公式见 :doc:`/Formula/k-integral/DCM_supply` 。
为了进一步贴合核函数的衰减形态，我们在原版 DCM 的基础上增加了上式最后一项。

