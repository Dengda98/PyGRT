:author: 朱邓达
:date: 2025-04-20

核函数 :math:`f-v` 谱图 
=========================

.. admonition:: 本页文档示例下载
    :class: tip

    :download:`kernel.tar.gz` |
    解压后进入示例目录，运行 ``bash run.sh`` 即可复现本页示例。

将不同频率、不同相速度下的核函数值绘制为 :math:`f-v` 谱图 [#]_ ，可以观察其中的频散特征。
:doc:`/Module/kernel` 模块可直接指定频率和相速度的采样范围及间隔，
省去从波数插值到相速度的步骤。

以薄层模型为例，

.. literalinclude:: mod1
    :language: text 

.. [#] 感谢席超强博士 `@xichaoqiang <https://github.com/xichaoqiang>`_ 的建议。


核函数文件
----------------------

使用 :command:`grt` 程序调用 :doc:`/Module/kernel` 模块计算核函数，

.. literalinclude:: run.sh
    :language: bash 
    :start-after: BEGIN KERNEL
    :end-before: END KERNEL

每个频率对应一个以 **C** 开头的文件，第一列 **c** 为相速度。
可用 :func:`pygrt.io.read_kernels_freqs` 一次读取多个频率的结果。

.. note::

    :doc:`/Module/kernel` 模块输出理论核函数值，
    与 :doc:`/Module/greenfn` 模块使用 **-S** 保存的积分中间结果在幅值上有差异。

.. note::

    注意其中使用了虚频率，这使得 :math:`f-v` 谱图中的高亮区域变宽，方便观察。



频散特征
----------------------------------

+ **虚部**

.. figure:: imag.svg
    :align: center

----------------------------------

+ **实部**

.. figure:: real.svg
    :align: center


----------------------------------


从图上可看到， **核函数** :math:`f-v` **谱图的虚部峰值正是频散曲线的位置** ，尽管其中不同震源的核函数幅值不同，但 :math:`q_m，w_m` 呈现的频散特征一致，这对应的是 **Rayleigh波频散** ，而 :math:`v_m` 对应的是 **Love波频散** 。

用户还可调整震源场点深度观察不同部分的能量变化，还可调整相速度范围观察泄露模 （leaky-mode）。
程序包为理论研究提供了便捷工具。
