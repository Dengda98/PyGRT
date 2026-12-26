.. include:: common_OPTs.rst_


strain
======

Compute the dynamic strain tensor from synthesized spatial derivatives of dynamic displacement


Synopsis
--------

**grt strain** |-G|\ *syn_dir* [ **-h** ]

Description
-----------

The :doc:`strain` module computes the dynamic strain tensor. The :doc:`syn` or :doc:`lamb` module must be run with **-e** to synthesize spatial derivatives of displacement. The formula is

.. math:: 

    e_{ij} = \dfrac{1}{2} \left( u_{i,j} + u_{j,i} \right) = \dfrac{1}{2} \left( \dfrac{\partial u_i}{\partial x_j} + \dfrac{\partial u_j}{\partial x_i}  \right)

The input directory *syn_dir*, specified by |-G|, is the output directory specified by **-O** in the :doc:`syn` or :doc:`lamb` module.
The :doc:`strain` module writes the six synthesized components to the same directory *syn_dir* as ``strain_??.sac``,
where ``??`` denotes the six component names, i.e., the subscripts :math:`ij` in the formula above.
For displacement synthesized in ZRT components, the six components are *ZZ,ZR,ZT,RR,RT,TT*;
for displacement synthesized in ZNE components, they are *ZZ,ZN,ZE,NN,NE,EE*.


Required Arguments
------------------

.. _-G:

**-G**\ *syn_dir*
    Output directory specified by **-O** in the :doc:`syn` or :doc:`lamb` module; synthesis must use **-e**.
    Either a single-receiver directory or a multi-receiver root directory may be specified; multiple receivers are processed and written back to their respective directories.


Examples
--------

+ :doc:`/Tutorial/dynamic/strain_stress/strain_stress`
