.. include:: common_OPTs.rst_


static_dilatation
=====================

Compute dilatation from synthesized spatial derivatives of static displacement


Synopsis
--------

**grt static dilatation** |-G|\ *ingrid* [ **-h** ]

Description
--------------

.. include:: explain_dilatation.rst_

The :doc:`static_dilatation` module writes the results back to the NetCDF file specified by |-G|
as the variable *dilatation*, using the same receiver layout as the synthesized displacement.


Required Arguments
------------------

.. _-G:

**-G**\ *ingrid*
    Output NetCDF file produced by the :doc:`static_syn` or :doc:`okada` module with **-e**.


Examples
--------

+ :doc:`/Tutorial/static/static_strain_stress/static_strain_stress`
