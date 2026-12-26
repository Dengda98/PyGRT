:author: 朱邓达
:date: 2026-09-16

lamb 模块
===================

.. admonition:: 本页文档示例下载
    :class: tip

    :download:`lamb.tar.gz` |
    解压后进入示例目录，运行 ``bash run.sh`` 即可复现本页示例。

:doc:`/Module/lamb` 模块利用三类 Lamb 问题的广义闭合解，
计算均匀各向同性弹性半空间中的动态全波解。
其底层由 :doc:`/Module/lamb1` 模块、:doc:`/Module/lamb2` 模块和
:doc:`/Module/lamb3` 模块支持，通过分量整理得到各类震源激发的三分量位移及其空间偏导数的 SAC 记录，
输出的文件形式对标 :doc:`/Module/syn` 模块。
也支持有限断层震源、任意点和有限断层接收。

下面在 :math:`V_P=8.0` km/s、:math:`V_S=4.62` km/s、
:math:`\rho=3.3` g/cm\ :sup:`3` 的均匀半空间中，计算震源深度为 5 km 的剪切源 (*strike/dip/rake=33/50/120*)，
在深度为 1 km，水平距离为 15 km，方位角为 30° 的接收点处记录的位移。
震源和接收点均位于地下，对应 :doc:`/Lamb_problem/lamb3/lamb3`。
广义闭合解和数值解都在合成时卷积宽度为 0.2 s 的三角波，并积分一次得到阶跃型位移。

.. tabs::

   .. group-tab:: CLI

      具体用法可见 :doc:`/Module/lamb` 模块。

      .. literalinclude:: run.sh
         :language: bash
         :start-after: BEGIN LAMB
         :end-before: END LAMB

   .. group-tab:: Python

      具体用法可见 :func:`lamb() <pygrt.analytic.lamb>` 函数。

      .. literalinclude:: plot_compare.py
         :language: python
         :start-after: BEGIN LAMB
         :end-before: END LAMB

.. figure:: lamb_compare.svg
   :align: center
   :width: 90%

   第三类 Lamb 问题中，广义闭合解与 :doc:`/Module/greenfn` 模块和 :doc:`/Module/syn` 模块
   计算的数值解在 ZNE 三个分量上的对比
