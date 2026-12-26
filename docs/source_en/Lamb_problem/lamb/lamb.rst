lamb module
===========

.. admonition:: Download the examples for this page
    :class: tip

    :download:`lamb.tar.gz` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

The :doc:`/Module/lamb` module uses generalized closed-form solutions to the three kinds
of Lamb's problem to compute the dynamic full-wave solution in a homogeneous isotropic
elastic half-space. It is supported internally by
the :doc:`/Module/lamb1`, :doc:`/Module/lamb2`, and :doc:`/Module/lamb3` modules.
After assembling the components, it produces SAC records of three-component
displacements and their spatial derivatives for different source types, with
an output format consistent with the :doc:`/Module/syn` module. Finite-fault
sources and arbitrary points or finite-fault receivers are also supported.

The example below calculates the displacement recorded at a receiver 1 km deep,
at an epicentral distance of 15 km and an azimuth of 30° from a shear source
at a depth of 5 km (*strike/dip/rake=33/50/120*) in a homogeneous half-space with
:math:`V_P=8.0` km/s, :math:`V_S=4.62` km/s, and :math:`\rho=3.3` g/cm\ :sup:`3`.
Both the source and receiver are buried, so this is
:doc:`/Lamb_problem/lamb3/lamb3`.
Both the generalized closed-form and numerical solutions are convolved with a triangular wave
of width 0.2 s during synthesis and integrated once to obtain step-like displacement.

.. tabs::

   .. group-tab:: CLI

      See the :doc:`/Module/lamb` module for detailed usage.

      .. literalinclude:: run.sh
         :language: bash
         :start-after: BEGIN LAMB
         :end-before: END LAMB

   .. group-tab:: Python

      See the :func:`lamb() <pygrt.analytic.lamb>` function for detailed usage.

      .. literalinclude:: plot_compare.py
         :language: python
         :start-after: BEGIN LAMB
         :end-before: END LAMB

.. figure:: lamb_compare.svg
   :align: center
   :width: 90%

   Comparison of the ZNE components of the generalized closed-form solution to
   Lamb's problem of the third kind and the numerical solution computed with the
   :doc:`/Module/greenfn` and :doc:`/Module/syn` modules
