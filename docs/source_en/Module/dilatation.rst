.. include:: common_OPTs.rst_


dilatation
==========

Compute dilatation from synthesized spatial derivatives of dynamic displacement


Synopsis
--------

**grt dilatation** |-G|\ *syn_dir* [ **-h** ]

Description
-----------

.. include:: explain_dilatation.rst_

The :doc:`dilatation` module writes :file:`dilatation.sac` in each receiver directory specified by |-G|,
with channel name *dilat*.


Required Arguments
------------------

.. _-G:

**-G**\ *syn_dir*
    Output directory produced by the :doc:`syn` or :doc:`lamb` module with **-e**.
    Either a single-receiver directory or a multi-receiver root directory may be specified.


Examples
--------

+ :doc:`/Tutorial/dynamic/strain_stress/strain_stress`
