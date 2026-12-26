Lamb's problem (Type I)
=======================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`lamb1.tar.gz` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

In Lamb's problem of the first kind, both the source and the receiver are located
on the free surface of a half-space. The goal is to determine the displacement
at the receiver.

.. tabs::

   .. group-tab:: CLI

      The :command:`grt` command provides the :doc:`/Module/lamb1` module for
      solving Lamb's problem of the first kind.

      .. literalinclude:: run.sh
         :language: bash
         :start-after: BEGIN LAMB1
         :end-before: END LAMB1

      Redirect the result to *lamb1.txt*. Its format is shown below: it records
      dimensionless time :math:`\bar{t}` and the dimensionless Green's function
      :math:`G_{ij}`, representing the displacement excited by a force in
      direction :math:`j` and recorded in direction :math:`i`.

      .. literalinclude:: head_lamb1
         :language: text

   .. group-tab:: Python

      Python provides the :func:`lamb1() <pygrt.analytic.lamb1>` function for
      solving Lamb's problem of the first kind. The function returns an array of
      dimensionless Green's functions ``G``.

      .. literalinclude:: lamb1_plot_time.py
         :language: python
         :start-after: BEGIN LAMB1
         :end-before: END LAMB1

Reproduction of results from the book
-------------------------------------

.. figure:: lamb1_time.svg
   :align: center

   Reproduction of Fig. 6.6.4 in the book

Comparison of frequency- and time-domain solutions
--------------------------------------------------

The frequency-domain solution shows a pronounced Gibbs effect at waveform
discontinuities.

.. figure:: lamb1_compare_freq_time.svg
   :align: center

Moving source
-------------

Using the generalized closed-form solution given in Chapter 9 of
《地震学中的 Lamb 问题（下）》, one can calculate the three-component displacement
excited by a vertically downward point force moving uniformly in the positive
:math:`x_1` direction. The speed is specified as :math:`c/\beta`.

.. tabs::

   .. group-tab:: CLI

      The :doc:`/Module/lamb1` module specifies the dimensionless velocity of
      the moving vertical force source through **-C<cbar>**.

      .. literalinclude:: run.sh
         :language: bash
         :start-after: BEGIN LAMB1 MOVING
         :end-before: END LAMB1 MOVING

      Redirect the result to *lamb1_moving.txt*. Its format is shown below: it
      records dimensionless time :math:`\bar{t}` and dimensionless
      three-component displacement.

      .. literalinclude:: head_lamb1_moving
         :language: text

   .. group-tab:: Python

      In Python, specify the dimensionless velocity of the vertical force source
      with the ``cbar`` parameter of :func:`lamb1() <pygrt.analytic.lamb1>`.

      .. literalinclude:: lamb1_plot_time.py
         :language: python
         :start-after: BEGIN LAMB1 MOVING
         :end-before: END LAMB1 MOVING

The following reproduces several results from Chapter 9 of the book.

.. figure:: lamb1_moving_source_9_4_1.svg
   :align: center

   Reproduction of Fig. 9.4.1: comparison of displacement components for a
   fixed vertical point force and a slowly moving vertical point force.

.. figure:: lamb1_moving_source_9_4_4.svg
   :align: center

   Reproduction of Fig. 9.4.4: surface-displacement waveforms along profiles on
   both sides of the :math:`x_1` axis.

.. figure:: lamb1_moving_source_9_4_5.svg
   :align: center

   Reproduction of Fig. 9.4.5: surface-displacement waveforms along profiles in
   front of and behind the direction of motion.
