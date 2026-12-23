:author: 朱邓达
:date: 2025-09-22

.. include:: common_OPTs.rst_


greenfn
=================

:简介: 使用广义反射透射系数矩阵法计算动态全波解格林函数

语法
-----------

**grt greenfn** 
|-M|\ *model*
( |-D|\ *depsrc/deprcv* | **-Ds**\ *source* **-Dr**\ *receiver* )
|-N|\ *nt/dt*\ [**+w**\ *zeta*][**+n**\ *fac*][**+f**]
|-R|\ *r1/r2/dr*\|\ *r1,r2,...*\|\ *file*
|-O|\ *outdir*
[ |-B|\ **f|F|r|R|h|H** ]
[ |-H|\ [*f1/f2*][**+l**\ *low*][**+h**\ *high*] ]
[ |-A|\ *tol* ]
[ |-K|\ [**+k**\ *k0*][**+s**\ *ampk*][**+v**\ *vmin*] ]
[ |-E|\ [**p**]\ *t0*\ [/*v0*] ]
[ |-P|\ *nthreads* ]
[ |-G|\ **e|v|h|s** ]
[ |-S|\ [*i1,i2,...*] ]
[ **-e** ]
[ **-s** ]
[ **-h** ]


描述
--------

:doc:`greenfn` 模块计算的格林函数波形按震中距 *r* 保存，路径为
``{outdir}/{model}_{depsrc}_{deprcv}_{r}/{stype}.sac`` ，
其中支持的格林函数类型 ``stype`` 详见 :ref:`grn_types` 。
同时会在 *outdir* 根目录保留一份模型文件副本（文件名为 ``-M`` 路径的 basename），
执行命令也会附加式地写入 ``{outdir}/command`` 。

震源和台站深度支持两种写法：**-D** 设置单个深度组合；**-Ds** 和
**-Dr** 分别设置深度列表，具体语法见下方 **-Ds/-Dr** 的说明，支持逗号列表、
等距范围和每行一个数值的文件。使用列表时，程序会对每个震源深度和台站深度组合分别计算，
结果仍按上述目录格式保存。

不同震源的格林函数单位为：

+ 爆炸源：  :math:`10^{-20} \, \frac{\text{cm}}{\text{dyne} \cdot \text{cm}}`  
+ 单力源：  :math:`10^{-15} \, \frac{\text{cm}}{\text{dyne}}`
+ 剪切源：  :math:`10^{-20} \, \frac{\text{cm}}{\text{dyne} \cdot \text{cm}}`



必选选项
----------

.. include:: explain_-M.rst_

.. include:: explain_-D.rst_

.. include:: explain_-Dmulti.rst_

.. include:: explain_-Nnt.rst_

.. include:: explain_-R.rst_

.. include:: explain_-O.rst_


可选选项
--------

.. include:: explain_-Bbound.rst_

.. _-H:

**-H**\ [*f1/f2*][**+l**\ *low*][**+h**\ *high*]
    指定计算频带 *[f1, f2]* 及两端的半余弦窗。

    + *f1* - 频带下限 (Hz) [-1]，取 -1 表示零频。
    + *f2* - 频带上限 (Hz) [-1]，取 -1 表示 |-N| 指定的原始奈奎斯特频率。
    + **+l**\ *low* - 低频端窗宽占所选带宽的比例 [0]。
    + **+h**\ *high* - 高频端窗宽占所选带宽的比例 [0.05]。

.. _-A:

**-A**\ *tol*
    自适应采样的容差 [1e-3]，容差越小，对核函数插值精度的要求越高。

.. _-K:

**-K**\ [**+k**\ *k0*][**+s**\ *ampk*][**+v**\ *vmin*]
    波数积分上限为

    .. math::

        k_{\max} = \sqrt{\left(\frac{k_0\pi}{h_s}\right)^2
                       + \left(\frac{\textit{<ampk>}\,\omega}{v_{\min}}\right)^2}

    其中 :math:`h_s=\max(|\mathrm{depsrc}-\mathrm{deprcv}|, 0.1)` km，:math:`\omega=2\pi f` 为角频率。

    + **+k**\ *k0* - 零频项系数，须非负 [50.0]。
    + **+s**\ *ampk* - 频率项的放大倍数，须非负 [2.0]。
    + **+v**\ *vmin* - 参考最小速度 (km/s)，须大于 0。
      默认 :math:`\max{(\min\limits_{i} (\alpha_i \cup \beta_i), 0.1)}` km/s。

.. include:: explain_-E.rst_

.. include:: explain_-P.rst_

.. include:: explain_-G.rst_

.. _-S:

**-S**\ [*i1,i2,...*]
    保存指定频点在波数积分过程中采样的核函数，每个频点对应一个文件
    ``{outdir}_grtstats/{model}_{depsrc}_{deprcv}/K_{iw}_{freq}`` 。
    索引从 0 开始，不能超过 *nt* 的一半。多个索引用逗号分隔，例如 **-S1,2** 。
    省略索引时保存所有参与计算的频点。
    可用 :doc:`/Module/ker2asc` 模块将文件转为文本格式。多深度计算时忽略此选项。
    
    使用 **-e** 时改为保存核函数对 :math:`z` 的偏导数。

.. include:: explain_-egrn.rst_

.. include:: explain_-silent.rst_

.. include:: explain_-h.rst_


示例
-------

详见教程：

+ :doc:`/Tutorial/dynamic/gfunc/gfunc`
+ :doc:`/Advanced/k-integral/k-integral`
+ :doc:`/Advanced/kernel/kernel`
