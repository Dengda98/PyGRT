:author: 朱邓达
:date: 2025-09-22


.. include:: common_OPTs.rst_


ker2asc
==================

:简介: 将二进制核函数文件转为 ASCII 文本


语法
-----------

**grt ker2asc** *kernelfile* [ **-h** ]


描述
--------

结果写入标准输出。第一列的含义由文件名决定。

+ **K** 开头的文件由 :doc:`greenfn` 模块或 :doc:`static_greenfn` 模块输出，第一列为波数 *k*。
+ **C** 开头的文件由 :doc:`kernel` 模块输出，第一列为相速度 *c*。

后面每两列分别为一个核函数的实部和虚部。
表头中的 **EX_q** 表示爆炸源对应的 :math:`q_0`，各分量的定义见 :doc:`/Tutorial/dynamic/gfunc/gfunc` 。

示例
------------

下面将 :doc:`greenfn` 模块输出的 5 Hz 核函数文件转为文本文件，
用 |GMT| 分别绘制 **EX_q** 实部和虚部的离散采样点。图中只显示波数为 0–20 rad/km 的部分。

.. gmtplot::

    # 示例模型
    cat > mod <<EOF
    0.0  4.0 2.7 2.5
    EOF

    grt greenfn -Mmod -D0/0 -N500/0.02 -OGRN -R10 -H5/5 -S50
    grt ker2asc GRN_grtstats/mod_0_0/K_0050_5.00000e+00 > stats

    gmt begin test png
        gmt plot stats -R0/20/-5000/3000 -JX12c/5c -Bxa5g5+l"k (rad/km)" -Bya2000g2000 -BWSen -i0,1 -Sc0.05c -Gblue -l"Real"
        gmt plot stats -i0,2 -Sc0.05c -Gorangered -l"Imag"
        gmt legend -DjTL+w2c+o0.1c -F+gwhite+c0.2p+p1p
    gmt end show
