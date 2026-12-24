:author: 朱邓达
:date: 2026-12-24

.. include:: common_OPTs.rst_


static_dilatation
=====================

:简介: 根据合成的静态位移空间导数计算体应变


语法
-----------

**grt static dilatation** |-G|\ *ingrid* [ **-h** ]

描述
--------------

.. include:: explain_dilatation.rst_

:doc:`static_dilatation` 模块将结果写回 |-G| 指定的 NetCDF 文件，
变量名为 *dilatation*，接收点布局与合成位移相同。


必选参数
------------

.. _-G:

**-G**\ *ingrid*
    :doc:`static_syn` 模块或 :doc:`okada` 模块使用 **-e** 合成的输出 NetCDF 文件。


示例
-------

详见 :doc:`/Tutorial/static/static_strain_stress/static_strain_stress`。
