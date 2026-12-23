:author: 朱邓达
:date: 2026-05-20

计算本征函数、群速度、频散敏感核
============================================

.. admonition:: 本页文档示例下载
    :class: tip

    :download:`eigenfunction.tar.gz <eigenfunction.tar.gz>` |
    解压后进入示例目录，运行 ``bash run.sh`` 即可复现本页示例。

本征值对应的位移应力解被称为本征函数，再基于变分理论计算出能量积分后可计算出群速度和频散敏感核 (|aki2009|; |yao2026|)。

命令行中使用 :doc:`/Module/eigenfn` 模块，Python 中对应 :meth:`PyModel1D.eigenfn() <pygrt.pymod.PyModel1D.eigenfn>`，
计算将基于 :doc:`/Module/eigenv` 模块的频散结果及其内嵌的模型。

首先计算频散，详见上一节 :doc:`/Tutorial/modal/eigenvalue/eigenvalue` 。

.. tabs::

    .. group-tab:: CLI

        如果要多次调用本模块，建议在调用 :doc:`/Module/eigenv` 模块时添加 **-I**，
        避免重复建立计算所需的 GRT 参考层索引（ NetCDF 文件中的 *ciref* 变量）。

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN DISPERSION
            :end-before: END DISPERSION

    .. group-tab:: Python

        如果要多次调用本函数，建议在调用 :meth:`eigenv() <pygrt.pymod.PyModel1D.eigenv>` 时指定 *build_iref=True*，
        避免重复建立计算所需的 GRT 参考层索引（ NetCDF 文件中的 *ciref* 变量）。

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN DISPERSION
            :end-before: END DISPERSION


本征函数
------------------

:doc:`/Module/eigenfn` 模块输出的本征函数已按面波合成公式中的分母归一化，
可以直接比较不同阶、不同频率下同一分量的振幅。

以下计算频率 1 Hz 时不同阶的本征函数，深度范围 [0, 50] km，间隔 0.1 km :

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN EIGENFN
            :end-before: END EIGENFN

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN EIGENFN
            :end-before: END EIGENFN

        可使用 :func:`read_eigenfunction() <pygrt.io.read_eigenfunction>` 读取本征函数结果。


.. figure:: eigenfunction.svg

群速度
-----------------

计算所有阶的相速度对应的群速度 :

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN GROUP
            :end-before: END GROUP

        :doc:`/Module/disp2asc` 模块也可将 |NetCDF| 格式的群速度频散转为文本格式。

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN GROUP
            :end-before: END GROUP

        可使用 :func:`read_dispersion() <pygrt.io.read_dispersion>` 读取群速度结果。


.. figure:: dispersion_py_group.svg


频散敏感核
-----------------

计算不同频率下基阶频散曲线的相/群速度频散敏感核，深度间隔 0.2 km :

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN SENS
            :end-before: END SENS

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN SENS
            :end-before: END SENS

        可使用 :func:`read_sensitivity() <pygrt.io.read_sensitivity>` 读取敏感核结果。


+ **相速度频散敏感核**

.. grid:: 2

    .. grid-item::

        .. figure:: csens_R.svg
    
    .. grid-item::

        .. figure:: csens_L.svg


+ **群速度频散敏感核**

.. grid:: 2

    .. grid-item::

        .. figure:: usens_R.svg
    
    .. grid-item::

        .. figure:: usens_L.svg

.. note:: 

    根据群速度和相速度的关系，

    .. math::

        U = \dfrac{c^2}{c - \omega \dfrac{\text{d} c}{\text{d} \omega}}

    群速度敏感核表达式为（其中 :math:`X` 表示 :math:`\alpha/\beta/\rho` ），

    .. math::

        \dfrac{\text{d} U}{\text{d} X} = \dfrac{U}{c} \left(2 - \dfrac{U}{c} \right) \dfrac{\text{d} c}{\text{d} X}
        + \omega \left( \dfrac{U}{c} \right)^2 \dfrac{\text{d}}{\text{d} \omega} \left(\dfrac{\text{d} c}{\text{d} X} \right)

    计算群速度敏感核时，需要通过频率差分估计相速度敏感核的频率偏导。
    :doc:`/Module/eigenfn` 模块默认使用已有频率做差分，也可通过 **-K** 的 **+s**\ *shift* 子选项指定频率偏移，
    重新计算后做差分（Python 中对应 *usens_shift* 参数，单位 Hz）。
