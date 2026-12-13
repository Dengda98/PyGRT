:author: 朱邓达
:date: 2025-04-19

峰谷平均法（Peak-Trough Averaging Method, PTAM）
=========================================================

具体原理很简洁易懂，从以下图像中你也能了解大概。详见 (|zhang2003|; |zhang2021|) 。

具体流程为，程序中在进行完离散波数积分后，继续增加k（同一频率下所有震中距复用DWM的统一dk），
使用PTAM寻找足够数量的波峰和波谷（内部设定为36个），
再对这些波峰波谷取缩减序列 :math:`M_i \leftarrow 0.5\times(M_i + M_{i+1})` ，得到估计的积分收敛值。
取缩减序列的C代码如下，

.. code-block:: C 

    for(int n=n1; n>1; --n){
        for(int i=0; i<n-1; ++i){
            arr[i] = 0.5*(arr[i] + arr[i+1]);
        }
    }


以下通过显式指定相关参数来使用峰谷平均法进行收敛。

.. tabs::  

    .. group-tab:: CLI

        .. literalinclude:: run_ptam/run.sh
            :language: bash
            :start-after: BEGIN DEPSRC 0.0 DGRN
            :end-before: END DEPSRC 0.0 DGRN

        输出的核函数文件会在  :rst:dir:`GRN_grtstats/milrow_{depsrc}_{deprcv}/` 路径下。

    .. group-tab:: Python

        .. literalinclude:: run_ptam/run.py
            :language: python
            :start-after: BEGIN DEPSRC 0.0 DGRN
            :end-before: END DEPSRC 0.0 DGRN

        输出的核函数文件会在 :rst:dir:`GRN_grtstats/milrow_{depsrc}_{deprcv}/` 路径下。

在 ``K_{iw}_{freq}`` 文件同级目录下，程序把 **PTAM过程中的核函数以及积分峰谷位置分为两个文件** 
保存在 ``PTAM_{ir}_{dist}/`` 目录下（ ``{ir}`` 为震中距索引， ``{dist}`` 为震中距），
其中  ``PTAM_{ir}_{dist}/K_{iw}_{freq}`` 为核函数文件（格式不变）， 
``PTAM_{ir}_{dist}/PTAM_{iw}_{freq}`` 为峰谷文件，其中记录积分值的峰谷。

.. note:: 

    :doc:`/Module/ker2asc` 模块也支持将 ``PTAM_{ir}_{dist}/PTAM_{iw}_{freq}`` 文件转为文本格式，

    .. literalinclude:: run_ptam/run.sh
        :language: bash
        :start-after: BEGIN grt.ker2asc ptam
        :end-before: END grt.ker2asc ptam

    输出的文件如下，

    .. literalinclude:: run_ptam/ptam_stats_head
        :language: text

    记录了不同震源、不同积分类型的峰谷位置。


绘制完整的积分过程时，只需向 :py:func:`pygrt.io.read_statsfile_ptam` 传入峰谷文件路径。
对于 PTAM 之前的积分，函数优先读取上一级目录中同一频点的 ``mK_{iw}_{freq}`` ，
若不存在则读取 ``K_{iw}_{freq}`` 。静态解按相同顺序查找 **mK** 和 **K** 。
PTAM 续积分始终读取峰谷文件所在目录中的 **K** 或 ``K_{iw}_{freq}`` 。

.. literalinclude:: run_ptam/run.py
    :language: python
    :start-after: BEGIN plot ptam
    :end-before: END plot ptam

.. figure:: run_ptam/SS_0_0.0_ptam_RI.svg
    :align: center


红十字为选取的波峰波谷，再取缩减序列即可得到估计的积分收敛值。


静态解的积分收敛性
-------------------------
以上部分是以动态解为例，静态解从积分类型、收敛特征、文件格式、绘图完全类似，只是不再有频率索引值。

.. note:: 

    核函数文件中记录的值非理论核函数值。对于静态解，还需乘 :math:`\left(\dfrac{1}{4\pi\mu}\right)`。

假设震源深度0.05km，场点位于地表，场点仅定义一个点(2,2)做示例，这里直接给出脚本。

.. tabs::  

    .. group-tab:: CLI

        .. literalinclude:: run_ptam/run.sh
            :language: bash
            :start-after: BEGIN SGRN
            :end-before: END SGRN

    .. group-tab:: Python

        .. literalinclude:: run_ptam/run.py
            :language: python
            :start-after: BEGIN SGRN
            :end-before: END SGRN

----------------------------------


+ **只使用离散波数积分**

.. figure:: run_ptam/SS_0_0.05_static.svg
    :align: center

----------------------------------


+ **使用峰谷平均法**
  
.. figure:: run_ptam/SS_0_0.05_ptam_static.svg
    :align: center
