:date: 2026-12-30

.. include:: common_OPTs.rst_

gcap
=================

使用 Cut and Paste (CAP) 算法从区域地震记录中反演双力偶震源机制和标量地震矩

语法
-----------

**grt gcap** *config.yaml* | |-T| | **-h**

描述
-----------

Cut and Paste (CAP) 是一种利用区域地震记录反演震源机制的算法。
该算法将地震记录分为 Pnl 波和面波两段，拟合观测波形时允许两段合成波形采用不同的时移
（Zhao and Helmberger, 1994），并利用不同震相之间的相对振幅约束震源参数
（Zhu and Helmberger, 1996）。

:doc:`gcap` 模块以 ZRT 三分量观测记录和 :doc:`greenfn` 模块计算的动态格林函数库为输入。
在双力偶震源假设下，程序在每个候选深度搜索最佳走向、倾角和滑动角，并求解标量地震矩。

.. _config.yaml:

*config.yaml*
    YAML 配置文件。请保留模板中的所有参数，文件中的相对路径以配置文件所在目录为准。

可选选项
-----------

.. _-T:

**-T**
    将带注释的默认配置文件打印到标准输出。

.. include:: explain_-h.rst_

示例
-----------

先导出模板，按实际数据修改 **config.yaml** 后再运行反演。

.. code-block:: bash

    grt gcap -T > config.yaml
    grt gcap config.yaml

完整示例见 :doc:`/Advanced/gcap/gcap`。

输出
---------------------

输出目录中的 **depths.dat** 给出各深度的最优解，**best** 为 1 的行对应全局最小误差。
**segments.dat** 记录各波形段的时移、相关系数和误差贡献。
同一深度各段的误差贡献之和即为 **depths.dat** 中的 **error**。

误差函数
---------------------

**error** 是所有参与拟合的波形段的加权残差能量与加权观测能量之比，

.. math::

    E = \frac{\displaystyle\sum_i W_i \sum_n \bigl[d_i(n)-s_i(n-k_i)\bigr]^2}
             {\displaystyle\sum_i W_i \sum_n d_i(n)^2} .

其中，:math:`n` 为采样点序号，:math:`d_i` 和 :math:`s_i` 分别为第 :math:`i` 段的观测和合成波形，
:math:`W_i` 为有效权重，:math:`k_i` 为合成波形的时移（采样点数，正值表示延后）。
两段波形均在窗外补零，移出观测窗的合成波形仍计入残差。

:math:`E` 越小，拟合越好。完全拟合时 :math:`E=0`，方差缩减率
:math:`\mathrm{VR}=(1-E)\times 100\%`。

默认配置文件
---------------------

每个参数均附有注释。

.. literalinclude:: ../../../pygrt/C_extension/src/tools/gcap/config.yaml
    :language: yaml

参考文献
------------------------

+ Zhao, L. S., and D. V. Helmberger (1994).
  Source estimation from broadband regional seismograms.
  Bulletin of the Seismological Society of America, 84(1), 91–104.
  doi: `10.1785/BSSA0840010091 <https://doi.org/10.1785/BSSA0840010091>`_

+ Zhu, L., and D. V. Helmberger (1996).
  Advancement in source estimation techniques using broadband regional seismograms.
  Bulletin of the Seismological Society of America, 86(5), 1634–1641.
  doi: `10.1785/BSSA0860051634 <https://doi.org/10.1785/BSSA0860051634>`_
