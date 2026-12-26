.. include:: common_OPTs.rst_


static_stress
=================

Compute the static stress tensor from synthesized spatial derivatives of static
displacement


Synopsis
--------

**grt static stress** |-G|\ *ingrid* [ **-h** ]

Description
--------------

The :doc:`static_stress` module reads the output of the :doc:`static_syn` module, computes the
static stress tensor, and writes the results back to the same file.
Synthesis must be performed with **-e**. The formula is

.. math:: 

    \sigma_{ij} = \lambda \delta_{ij} e_{kk} + 2 \mu e_{ij} = \lambda \delta_{ij} u_{k,k} + \mu \left( u_{i,j} + u_{j,i} \right)

The input file *ingrid*, specified by |-G|, is an output file of the :doc:`static_syn` module.

The :doc:`static_stress` module writes six components to *ingrid* as variables named ``stress_??``,
where ``??`` denotes the six component names, corresponding to the subscripts :math:`ij` above.
For displacement synthesized in ZRT components, the six components are *ZZ,ZR,ZT,RR,RT,TT*;
for displacement synthesized in ZNE components, they are *ZZ,ZN,ZE,NN,NE,EE*.


Required Arguments
------------------

.. _-G:

**-G**\ *ingrid*
    Output NetCDF file specified by **-O** in the :doc:`static_syn` module. Synthesis must use
    **-e**.
    The tensor results are written back to the same file.


Examples
--------

+ :doc:`/Tutorial/static/static_strain_stress/static_strain_stress`
