:author: 朱邓达
:date: 2026-12-24

.. include:: common_OPTs.rst_


dilatation
==============

:简介: 根据合成的动态位移空间导数计算体应变


语法
-----------

**grt dilatation** |-G|\ *syn_dir* [ **-h** ]

描述
--------------

.. include:: explain_dilatation.rst_

:doc:`dilatation` 模块在 |-G| 指定的每个接收目录下写入 :file:`dilatation.sac`，
通道名为 *dilat*。


必选参数
------------

.. _-G:

**-G**\ *syn_dir*
    :doc:`syn` 模块或 :doc:`lamb` 模块使用 **-e** 合成的输出目录。
    可以指定单个接收目录或多台根目录。


示例
-------

详见 :doc:`/Tutorial/dynamic/strain_stress/strain_stress`。
