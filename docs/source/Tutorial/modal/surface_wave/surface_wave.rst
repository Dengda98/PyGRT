:author: 朱邓达
:date: 2026-05-20

计算面波格林函数
============================================

.. admonition:: 本页文档示例下载
    :class: tip

    :download:`surface_wave.tar.gz <surface_wave.tar.gz>` |
    解压后进入示例目录，运行 ``bash run.sh`` 即可复现本页示例。

根据留数定理，本征值处对波数积分的贡献可以解析地表达。将多个本征值得到的贡献叠加起来就得到面波格林函数，
这个方法也被称为 **模态叠加法（Modal Summation Method）** 。 |yao2026p| 给出了推导过程和具体公式，这里不再重复。

命令行中使用 :doc:`/Module/modsum` 模块，Python 中对应 :meth:`PyModel1D.modsum() <pygrt.pymod.PyModel1D.modsum>`，
计算将基于 :doc:`/Module/eigenv` 模块的频散结果及其内嵌的模型。
:doc:`/Module/modsum` 模块保存的波形格式与 :doc:`/Module/greenfn` 模块一致。

示例程序
-----------

假设在 :file:`milrow` 模型中，震源深度 2 km，接收点位于地表，震中距为 100 km，
对比位错源的全波解和不同阶面波解的波形。
其中面波波形的时域长度和间隔通过 :doc:`/Module/eigenv` 模块中频域的设置间接确定，
即 *T = 1 / df* , *dt = 1 / (2\*fmax)* 。

.. tabs::

    .. group-tab:: CLI

        如果要多次调用本模块，建议在调用 :doc:`/Module/eigenv` 模块时添加 **-I**，
        避免重复建立计算所需的 GRT 参考层索引（ NetCDF 文件中的 *ciref* 变量）。

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN
            :end-before: END

    .. group-tab:: Python

        :meth:`modsum() <pygrt.pymod.PyModel1D.modsum>` 未显式传入 *output_path* 时，会将结果写入构造
        :class:`~pygrt.pymod.PyModel1D` 时指定的 *grn* 根目录。
        下例与 CLI 一样为不同阶数指定了各自的输出目录。

        如果要多次调用本函数，建议在调用 :meth:`eigenv() <pygrt.pymod.PyModel1D.eigenv>` 时指定 *build_iref=True*，
        避免重复建立计算所需的 GRT 参考层索引（ NetCDF 文件中的 *ciref* 变量）。

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN
            :end-before: END


下图中虚线为全波解，实线为面波解。

+ **0 阶面波**

.. figure:: compare_0.svg

+ **1 阶面波**

.. figure:: compare_1.svg

+ **2 阶面波**

.. figure:: compare_2.svg


+ **所有阶面波**

.. figure:: compare_all.svg
