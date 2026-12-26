.. include:: common_OPTs.rst_


travt
=====

Compute first-arrival P- and S-wave travel times in a layered half-space

Synopsis
--------

**grt travt**
|-M|\ *model*
|-D|\ *depsrc/deprcv*
|-R|\ *r1/r2/dr*\|\ *r1,r2,...*\|\ *file*
[ **-h** ]

Description
-----------

The :doc:`travt` module uses an exhaustive search to find the earliest arrivals.
For fixed source and receiver positions, it considers the possible layers in which the wave travels along an interface and selects the path with the shortest travel time.
Results are printed to standard output.


Required Arguments
------------------

.. include:: explain_-M.rst_

.. include:: explain_-D.rst_

.. include:: explain_-R.rst_
