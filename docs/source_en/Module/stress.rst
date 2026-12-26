.. include:: common_OPTs.rst_


stress
======

Compute the dynamic stress tensor from synthesized spatial derivatives of dynamic displacement


Synopsis
--------

**grt stress** |-G|\ *syn_dir* [ **-h** ]

Description
-----------

The :doc:`stress` module computes the dynamic stress tensor. The :doc:`syn` or :doc:`lamb` module must be run with **-e** to synthesize spatial derivatives of displacement. The formula is

.. math:: 

    \sigma_{ij} = \lambda \delta_{ij} e_{kk} + 2 \mu e_{ij} = \lambda \delta_{ij} u_{k,k} + \mu \left( u_{i,j} + u_{j,i} \right)

The input directory *syn_dir*, specified by |-G|, is the output directory specified by **-O** in the :doc:`syn` or :doc:`lamb` module.
The :doc:`stress` module writes the six synthesized components to the same directory *syn_dir* as ``stress_??.sac``,
where ``??`` denotes the six component names, i.e., the subscripts :math:`ij` in the formula above.
For displacement synthesized in ZRT components, the six components are *ZZ,ZR,ZT,RR,RT,TT*;
for displacement synthesized in ZNE components, they are *ZZ,ZN,ZE,NN,NE,EE*.

Stress is in dyne/cm² (0.1 Pa).


Required Arguments
------------------

.. _-G:

**-G**\ *syn_dir*
    Output directory specified by **-O** in the :doc:`syn` or :doc:`lamb` module; synthesis must use **-e**.
    Either a single-receiver directory or a multi-receiver root directory may be specified; multiple receivers are processed and written back to their respective directories.


Examples
--------

+ :doc:`/Tutorial/dynamic/strain_stress/strain_stress`
