:author: 朱邓达
:date: 2026-05-20

.. include:: common_OPTs.rst_


modsum
=================

:简介: 基于面波频散结果，使用模态叠加法计算面波格林函数

语法
-----------

**grt modsum** 
|-C|\ *path*
( |-D|\ *depsrc/deprcv* | **-Ds**\ *source* **-Dr**\ *receiver* )
|-R|\ *r1/r2/dr*\|\ *r1,r2,...*\|\ *file*
|-O|\ *outdir*
[ |-F|\ *f1/f2* ]
[ |-N|\ [*n1*][/\ *n2*][/\ *dn*] ]
[ |-W|\ *fac* ]
[ |-E|\ [**p**]\ *t0*\ [/*v0*] ]
[ |-P|\ *nthreads* ]
[ |-G|\ **e|v|h|s** ]
[ **-e** ]
[ **-s** ]
[ **-h** ]


描述
--------

基于 :doc:`eigenv` 模块计算的相速度频散结果及其内嵌的模型，
:doc:`modsum` 模块使用模态叠加法计算不同震源的面波格林函数，
结果的保存方式与 :doc:`greenfn` 模块所实现的完全相同。
同时会在 *outdir* 根目录写出模型文件（文件名为频散结果中保存的模型名），
执行命令也会附加式地写入 ``{outdir}/command`` 。
:doc:`modsum` 模块要求 :doc:`eigenv` 模块计算频散时，**-F** 必须设置等间隔频率，而非周期
（即 **-F** 中不可使用 **+p**）。

若后续需多次运行本模块，可在 :doc:`eigenv` 模块计算频散时添加 **-I**，
预先将 GRT 参考层索引保存为频散 NetCDF 文件中的变量 *ciref*，避免多次重复构建。

震源和台站深度可以使用 **-D** 指定单个组合，也可以使用成对的 **-Ds/-Dr** 指定深度列表，
具体语法见下方 **-Ds/-Dr** 的说明。程序会循环计算每个深度组合，
并将结果按与 :doc:`greenfn` 模块相同的目录格式保存，不进行深度插值。

必选选项
----------

.. include:: explain_-Ceigv.rst_

.. include:: explain_-D.rst_

.. include:: explain_-Dmulti.rst_

.. include:: explain_-R.rst_

.. include:: explain_-O.rst_


可选选项
--------

.. _-F:

**-F**\ *f1/f2* 
    从频散结果中挑选频段 *[f1,f2]* 进行处理（默认全部）。

.. include:: explain_-Nmodes.rst_

.. _-W:

**-W**\ *fac*
    频率域插值倍数[1]。即在做逆傅里叶变换时，在频域上最高频后补零，
    相当于 *nt* ← *nt* \* *fac* , *dt* ← *dt* / *fac* ，使计算的波形更平滑。
    该选项与 :doc:`greenfn` 模块的 **-N** 中 **+n**\ *fac* 的含义一致。

.. include:: explain_-E.rst_

.. include:: explain_-P.rst_

.. include:: explain_-G.rst_

.. include:: explain_-egrn.rst_

.. include:: explain_-silent.rst_

.. include:: explain_-h.rst_


示例
-------

+ :doc:`/Tutorial/modal/surface_wave/surface_wave`
