:author: 朱邓达
:date: 2026-12-30

用 CAP 方法反演双力偶震源机制
==================================

.. admonition:: 本页文档示例下载
    :class: tip

    :download:`gcap.tar.gz` |
    解压后进入示例目录，运行 ``bash run.sh --local`` 即可复现本页示例。

Cut and Paste (CAP) 是一种利用区域地震记录反演震源机制的算法。
Zhao and Helmberger (1994) 将每个台站的宽频带地震记录分为 Pnl 波和面波两段，
拟合观测波形时允许两段合成波形采用不同的时移。
这样可以减小速度模型不准确导致的走时误差对反演的影响。
Zhu and Helmberger (1996) 进一步利用不同震相之间的相对振幅来约束震源参数。

**PyGRT** 的 :doc:`/Module/gcap` 模块采用 CAP 算法，结合三分量观测记录和
:doc:`/Module/greenfn` 模块计算的动态格林函数，反演双力偶震源机制和标量地震矩。

下面以 `2026 年 11 月 20 日美国加州 Pinnacles 地震 <https://earthquake.usgs.gov/earthquakes/eventpage/nc75468702/executive>`_
为例，先计算格林函数库，再下载和预处理观测记录，最后设置台站权重和时间窗，配置并运行反演。

计算格林函数库
------------------------

本例采用 `GIL7 模型 <https://escholarship.org/content/qt7d33j4j8/qt7d33j4j8.pdf#page=113>`_，具体如下。

.. literalinclude:: gil7
    :language: text

用 :doc:`/Module/greenfn` 模块计算格林函数库，将采样间隔设为 **0.2 s**。
台站位于地表，震源深度为 2–20 km，震中距为 50–200 km，深度和距离的步长均为 2 km。

.. literalinclude:: run.sh
    :language: bash
    :start-after: BEGIN GREENFN
    :end-before: END GREENFN
    :dedent: 4

下载和预处理观测记录
------------------------

使用 ObsPy 从美国地质调查局 (USGS) 获取发震时刻和震中位置，
从 `北加州地震数据中心 (NCEDC) <https://service.ncedc.org/>`_ 下载 BK 台网 10 个宽频带台站的
仪器响应和三分量波形。原始记录从发震前 180 s 开始，至发震后 300 s 结束。

.. figure:: map.svg
    :align: center
    :width: 60%

    红点表示震中，蓝色三角形表示 10 个 BK 台站。引线连接的震源球表示 USGS 地震目录中的首选矩张量解（NC）。

检查记录的完整性后，去趋势、加窗并去除仪器响应，得到地动速度（cm/s）。
:doc:`/Module/gcap` 模块要求格林函数库与观测数据的采样率保持一致，因此将观测记录重采样至 **5 Hz**。

将 ZNE 三分量记录旋转至 ZRT 坐标系。

将处理后的三分量记录按台站保存为 SAC 文件时，必须正确设置头段变量 **B** （记录起始时刻）、
**O** （发震时刻）、**DIST** （震中距，km）和 **AZ** （震源到台站的方位角，°）。

台站权重和时间窗
------------------------

:doc:`/Module/gcap` 模块通过权重文件选择参与反演的台站和波形段。
以下是本例 10 个台站的完整权重文件，每个台站占一行。

.. literalinclude:: weight.dat
    :language: text

+ **第 1 列** 为台站名，须与观测记录的台站目录名和 SAC 文件名前缀一致。
+ **第 2–6 列** 依次为 Pnl 波 Z、R 分量和面波 Z、R、T 分量的权重，取非负值。
  若某台站的面波 T 分量噪声较强，可单独将该行的 **SurfT** 设为 0。
+ **第 7–8 列** 和 **第 9–10 列** 分别给出 Pnl 波和面波时间窗的起止时刻，
  单位为秒，相对于发震时刻。任一对填 **0 0** 表示对该波型自动截窗。

本例中，每个台站的 5 个波形段权重均为 1，Pnl 波和面波均采用自动截窗。

配置并运行反演
------------------------

:doc:`/Module/gcap` 模块接受一个参数文件（这里命名为 config.yaml）。本例的参数配置如下。

.. literalinclude:: config.yaml
    :language: yaml

在命令行以如下方式运行反演：

.. literalinclude:: run.sh
    :language: bash
    :start-after: BEGIN GCAP
    :end-before: END GCAP
    :dedent: 4

反演结果
------------------------

使用 :func:`~pygrt.plot.plot_gcap_depth` 和 :func:`~pygrt.plot.plot_gcap_fit`
分别绘制深度搜索曲线和最佳深度的波形拟合图。

震源机制反演结果受地下介质模型参数、各波形段的权重和反演方法等因素影响。
因此，即使针对同一次地震，不同研究者或机构给出的震源机制也可能有所不同。
要确定差异的具体原因，还需进一步对比所用的观测数据、模型和反演设置。

.. figure:: depth.svg
    :align: center

    不同震源深度下的最优震源机制与最小误差。

.. figure:: fit.svg
    :align: center
    :width: 100%

    观测波形（黑）与合成波形（红）的拟合。波形下方标注时移（s）和相关系数（%）。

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
