:author: 朱邓达
:date: 2026-05-20

计算频散曲线
====================

.. admonition:: 本页文档示例下载
    :class: tip

    :download:`eigenvalue.tar.gz <eigenvalue.tar.gz>` |
    解压后进入示例目录，运行 ``bash run.sh`` 即可复现本页示例。

.. note::

    自 v0.19.1 起，全固体模型中的 Rayleigh 波和 Love 波默认使用 Fast Delta Matrix（FDM）来定义久期函数 (|buchen1996|)。
    其中 Rayleigh 波使用自适应搜根（|ars2026|），Love 波则利用 Sturm-Liouville 理论，由位移节点计数确定区间内有几个零点，
    再用通用搜根算法定位零点。
    含液体层的模型仍使用 GRT 久期函数。

频散曲线上每个点对应的相速度被称为面波本征值。计算面波相速度频散曲线时，
命令行中使用 :doc:`/Module/eigenv` 模块，Python 中对应 :meth:`PyModel1D.eigenv() <pygrt.pymod.PyModel1D.eigenv>`。

以下示例使用如下层状模型，文件命名为 :file:`mod2` :

.. literalinclude:: mod2
    :language: text


示例程序
-----------

计算 :file:`mod2` 模型中的 Rayleigh 波和 Love 波的所有阶频散曲线，频率 5 Hz 以下，间隔 0.01 Hz。

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN DISPERSION
            :end-before: END DISPERSION

        如果仅想要快速浏览，可使用 :doc:`/Module/disp2asc` 模块将 |NetCDF|
        格式的频散转为文本格式，方便简单阅读结果以及使用 |GMT| 绘制。

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN DISPERSION
            :end-before: END DISPERSION

        可使用 :func:`read_dispersion() <pygrt.io.read_dispersion>` 读取频散结果。


计算结果分别导出为 |NetCDF| 经典格式。


.. figure:: dispersion_py.svg

绘制久期函数
---------------------

面波本征值可通过搜索久期函数的零点得到 (|yao2026|)。
以下使用 :doc:`/Module/eigenv` 模块，绘制频率 1 Hz 处 Rayleigh 波和 Love 波各自的 GRT 与 FDM 久期函数。
这里通过使用 **-T+u4** 进行均匀采样来用于绘图。

GRT 久期函数为复数，使用 **-G** （Python 中设置 *use_opt=False*）导出：

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN SECFUNC GRT
            :end-before: END SECFUNC GRT

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN SECFUNC GRT
            :end-before: END SECFUNC GRT

.. figure:: grt_secfunc.svg
    :align: center

    Rayleigh 波和 Love 波的 GRT 久期函数

FDM 久期函数为实数，使用默认设置导出：

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN SECFUNC FDM
            :end-before: END SECFUNC FDM

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN SECFUNC FDM
            :end-before: END SECFUNC FDM

.. figure:: fdm_secfunc.svg
    :align: center

    Rayleigh 波和 Love 波的 FDM 久期函数，虚部为零
