.. include:: common_OPTs.rst_


rotation
========

Compute the dynamic rotation tensor from synthesized spatial derivatives of dynamic displacement


Synopsis
--------

**grt rotation** |-G|\ *syn_dir* [ **-h** ]

Description
-----------

The :doc:`rotation` module computes the dynamic rotation tensor. The :doc:`syn` or :doc:`lamb` module must be run with **-e** to synthesize spatial derivatives of displacement. The formula is

.. math:: 

    w_{ij} = \dfrac{1}{2} \left( u_{i,j} - u_{j,i} \right) = \dfrac{1}{2} \left( \dfrac{\partial u_i}{\partial x_j} - \dfrac{\partial u_j}{\partial x_i}  \right)

The input directory *syn_dir*, specified by |-G|, is the output directory specified by **-O** in the :doc:`syn` or :doc:`lamb` module.
The :doc:`rotation` module writes the three synthesized components to the same directory *syn_dir* as ``rotation_??.sac``,
where ``??`` denotes the three component names, i.e., the subscripts :math:`ij` in the formula above.
For displacement synthesized in ZRT components, the three components are *ZR,ZT,RT*;
for displacement synthesized in ZNE components, they are *ZN,ZE,NE*.


Required Arguments
------------------

.. _-G:

**-G**\ *syn_dir*
    Output directory specified by **-O** in the :doc:`syn` or :doc:`lamb` module; synthesis must use **-e**.
    Either a single-receiver directory or a multi-receiver root directory may be specified; multiple receivers are processed and written back to their respective directories.


Examples
--------

+ :doc:`/Tutorial/dynamic/strain_stress/strain_stress`
