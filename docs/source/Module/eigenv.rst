:author: 朱邓达
:date: 2026-05-20

.. include:: common_OPTs.rst_


eigenv
=================

:简介: 计算面波频散曲线

语法
-----------

**grt eigenv** 
|-M|\ *model*
|-S|\ **R|L**
(
|-C|\ *path*
|-F|\ *f1*\ [/\ *f2/df*][**+p**]
|
|-X|\ *freq*\ [**+c**\ *cmin*/\ *cmax*][**+i**\ *iref*]
)
[ |-N|\ [*max_order*] ]
[ |-T|\ [**+t**\ *tol*][**+c**\ *cgap*][**+r**\ *thrd*][**+v**\ *vgap*][**+u**\ *dc*] ]
[ |-B|\ **f|F|r|R|h|H** ]
[ |-V|\ *cmin/cmax* ]
[ |-G| ]
[ |-I| ]
[ |-P|\ *nthreads* ]
[ **-s** ]
[ **-h** ]


描述
--------

给定层状介质模型和频率后，久期函数以相速度为自变量，其零点给出该频率下各阶面波的相速度。
一些文献亦称其为频散函数。
当两端均为有限边界时，R、L 类型分别对应板层中的 P-SV、SH 导波。

默认使用 Fast Delta Matrix（FDM）久期函数 (|buchen1996|)，
Rayleigh 波采用自适应采样搜根 (|ars2026|)，Love 波基于 Sturm-Liouville 理论进行位移节点计数确定含根区间。
使用 |-G| 可切换到广义反射透射系数矩阵（GRT）久期函数。
顶底边界条件由 |-B| 设置，后续 :doc:`eigenfn` 和 :doc:`modsum` 模块自动沿用。
结果保存为 |NetCDF| 网格格式。
如果使用 ``ncdump -h`` 命令查看该文件的基本信息，结果类似于：
::

    netcdf phase_R {
    dimensions:
            freq = 500 ;
            freqmode = 13700 ;
            mode = 54 ;
            layer = 4 ;
            model_param = 6 ;
    variables:
            double freq(freq) ;
            int cnum(freq) ;
            int mode(mode) ;
            double model(layer, model_param) ;
            double c(freqmode) ;

    // global attributes:
                    :command = "grt eigenv -Mmod2 -SR -F0/5/0.01 -N -Cphase_R.nc" ;
                    :modelname = "mod2" ;
                    :isRayl = 1 ;
    }

.. grid:: 3
    :gutter: 4
    :margin: 3

    .. grid-item:: **维度（dimensions）**
        :columns: auto 

        + ``freq`` - 频率点数
        + ``freqmode`` - 全部频率下频散点展平后的总点数，
          可用 ``cnum`` 还原每个频率对应哪些点
        + ``mode`` - 当前结果包含的阶数个数
        + ``layer`` - 模型层数
        + ``model_param`` - 模型参数列数（6列：Thk, Va, Vb, Rho, Qa, Qb）
    
    .. grid-item:: **变量（variables）**
        :columns: auto 

        + ``freq`` - 频率数组 (Hz)
        + ``cnum`` - 不同频率下的相速度点数
        + ``mode`` - 各阶的阶号，本模块写出为从 0 起的连续编号。
          第 *i* 个频率的频散点对应 ``mode`` 的前 ``cnum[i]`` 个值
        + ``c`` - 每个频散点的相速度 (km/s)
        + ``ciref`` - 每个相速度对应的 GRT 参考层索引，GRT 搜根始终保存，优化算法则使用 |-I| 时保存
        + ``model`` - 模型矩阵（Thk/Va/Vb/Rho/Qa/Qb）
    
    .. grid-item:: **全局属性（global attributes）**
        :columns: auto 

        + ``command`` - 生成该文件的命令
        + ``modelname`` - 模型文件名
        + ``isRayl`` - 是否为Rayleigh波结果


必选选项
----------

.. include:: explain_-M.rst_

.. include:: explain_-Ceigv.rst_

.. _-S:

**-S**\ **R|L**
    计算 **R**\ ayleigh 波频散还是 **L**\ ove 波频散。

.. _-F:

**-F**\ *f1*\ [/\ *f2/df*][**+p**]
    设置要计算的频率，有以下几种用法：

    + **-F**\ *f1* - 单个频率 *f1* ，单位 Hz
    + **-F**\ *f1/f2/df* - 从频率 *f1* 到 *f2* ，间距 *df* 的一系列等距频率，单位 Hz
    
    在以上用法后加上 **+p** ，则 *f1,f2,df* 均变为周期，单位 secs。
    例如 **-F**\ 0/10/2+p 表示计算周期 2s, 4s, 6s, 8s, 10s 处的频散。
    
    **注：** 在使用 *f1/f2/df* 定义等距频率点时，为了方便，用户可以设置 *f1=0*，
    此时程序会自动跳到下一个频率点 (*df*)。


可选选项
--------

.. _-N:

**-N**\ [*max_order*]
    设置计算的最大阶数，0 对应基阶。

    + 如果不使用 **-N** ，默认仅计算基阶，相当于设置 **-N**\ *0*
    + 如果省略 *max_order* ，即仅给定 **-N** ，则尽可能计算所有阶。

.. _-X:

**-X**\ *freq*\ [**+c**\ *cmin*/\ *cmax*][**+i**\ *iref*]
    在频率 *freq* Hz 下输出久期函数采样值。相速度范围由 **+c** 或 |-V| 指定，省略时使用自动范围。
    **+i** 按原模型从 0 开始指定 GRT 参考层 *iref*，须同时设置 |-G| 。
    对于由液体分隔的 Love 波，默认从浅到深分别采样各固体区段，指定 **+i** 时只采样该层所属的固体区段。
    使用 **-X** 时不能同时设置 |-F| 或 |-C| 。标准输出依次为相速度、函数实部和函数虚部，FDM 的虚部列为零。
    采样间隔受搜根方法控制，详见 |-T| 。

.. _-T:

**-T**\ [**+t**\ *tol*][**+c**\ *cgap*][**+r**\ *thrd*][**+v**\ *vgap*][**+u**\ *dc*]
    设置搜根过程中的一些参数，绝大多数情况下默认参数即可。

    + **+t**\ *tol* - 自适应采样的误差阈值 :math:`10^{-\it \text{tol}}`，
      FDM 久期函数的自适应采样默认为 2，GRT 方法默认为 3。Love 波默认由零点计数确定搜索区间。
    + **+c**\ *cgap* - 同频率下相邻零点的最小相速度间隔 :math:`10^{-\it \text{cgap}}` km/s，
      FDM 搜根默认为 9，GRT 搜根默认为 7。
    + **+r**\ *thrd* - GRT 搜根及 |-I| 选取参考层的久期函数振幅阈值
      :math:`10^{-\it \text{thrd}}`，默认为 4。
    + **+v**\ *vgap* - 零点位置与模型速度的最小间隔 :math:`10^{-\it \text{vgap}}` km/s，
      默认为 7，仅用于 GRT 搜根。
    + **+u**\ *dc* - 改用固定相速度间隔 :math:`10^{-\it \text{dc}}` km/s 采样，
      也适用于 |-X| 输出。FDM 搜根时，两种波均使用网格上相邻采样点的函数符号变化确定含根区间。

.. include:: explain_-Bbound.rst_

有限底界面位于模型最后一行的层顶。顶部为半空间时，第一行的层厚用于确定该半空间与下一层的界面深度。

.. _-V:

**-V**\ *cmin/cmax*
    设置相速度搜索区间，单位 km/s，要求 :math:`0 \le cmin < cmax`。
    两端均为自由或刚性边界时须指定范围，含液体模型的 Love 波除外。
    半空间模型的搜索上限受半空间波速限制。对 Love 波，仅与该固体区段相连的固体半空间限制上限。
    不能同时设置 **-X+c**。

.. _-G:

**-G**
    搜根或使用 |-X| 采样时选用 GRT 久期函数。

.. _-I:

**-I**
    建立 GRT 参考层索引，并保存为频散 NetCDF 文件中的变量 *ciref*，
    供后续 :doc:`eigenfn` 和 :doc:`modsum` 模块使用，避免它们重复建立该变量。
    仅对优化方法生效；GRT 方法始终保存索引。

.. include:: explain_-P.rst_
.. 
    
    :doc:`eigenv` 模块基于 OpenMP 会自动并行搜索不同频率的频散结果，提高计算效率。

.. include:: explain_-silent.rst_

.. include:: explain_-h.rst_


示例
-------

+ :doc:`/Tutorial/modal/eigenvalue/eigenvalue`


参考文献
------------

+ Buchen, P. W., and Ben-Hador, R. (1996). Free-mode surface-wave computations.
  Geophysical Journal International, 124(3), 869–887.
  doi: `10.1111/j.1365-246X.1996.tb05642.x <https://doi.org/10.1111/j.1365-246X.1996.tb05642.x>`_
