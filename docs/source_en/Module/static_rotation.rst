.. include:: common_OPTs.rst_


static_rotation
=======================

Compute the static rotation tensor from synthesized spatial derivatives of static
displacement


Synopsis
--------

**grt static rotation** |-G|\ *ingrid* [ **-h** ]

Description
--------------

The :doc:`static_rotation` module reads the output of the :doc:`static_syn` module, computes the
static rotation tensor, and writes the results back to the same file.
Synthesis must be performed with **-e**. The formula is

.. math:: 

    w_{ij} = \dfrac{1}{2} \left( u_{i,j} - u_{j,i} \right) = \dfrac{1}{2} \left( \dfrac{\partial u_i}{\partial x_j} - \dfrac{\partial u_j}{\partial x_i}  \right)

The input file *ingrid*, specified by |-G|, is an output file of the :doc:`static_syn` module.

The :doc:`static_rotation` module writes three components to *ingrid* as variables named
``rotation_??``,
where ``??`` denotes the three component names, corresponding to the subscripts :math:`ij` above.
For displacement synthesized in ZRT components, the three components are *ZR,ZT,RT*;
for displacement synthesized in ZNE components, they are *ZN,ZE,NE*.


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
