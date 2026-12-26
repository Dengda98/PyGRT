Lamb's problem (Type II)
========================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`lamb2.tar.gz` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

In Lamb's problem of the second kind, the source is buried and the receiver is
on the free surface of a half-space. The reverse case can be handled using
the reciprocity theorem.

.. tabs::

   .. group-tab:: CLI

      The :command:`grt` command provides the :doc:`/Module/lamb2` module for
      solving Lamb's problem of the second kind.

      .. literalinclude:: run.sh
         :language: bash
         :start-after: BEGIN LAMB2
         :end-before: END LAMB2

      Redirect the result to *lamb2.txt*. Its format is shown below: it records
      dimensionless time :math:`\bar{t}` and the dimensionless Green's function
      :math:`G_{ij}`, representing the displacement excited by a force in
      direction :math:`j` and recorded in direction :math:`i`.

      .. literalinclude:: head_lamb2
         :language: text

      More output can be obtained by specifying **-S**:

      + First spatial derivative with respect to the source coordinates
        :math:`G_{ij,k'}`, namely :math:`\dfrac{\partial G_{ij}}{\partial x'_{k'}}`

      .. literalinclude:: head_lamb2_source
         :language: text

      + First spatial derivative with respect to the receiver coordinates
        :math:`G_{ij,k}`, namely :math:`\dfrac{\partial G_{ij}}{\partial x_k}`

      .. literalinclude:: head_lamb2_receiver
         :language: text

      + Second mixed derivative with respect to receiver and source coordinates
        :math:`G_{ij,k,k'}`, namely
        :math:`\dfrac{\partial^2 G_{ij}}{\partial x_k \partial x'_{k'}}`

      .. literalinclude:: head_lamb2_mixed
         :language: text

   .. group-tab:: Python

      Python provides the :func:`lamb2() <pygrt.analytic.lamb2>` function,
      which directly returns four arrays, ``G, Gs, Gr, Grs``, representing the
      Green's function, source first spatial derivative, receiver first spatial
      derivative, and mixed second spatial derivative, respectively.

      .. literalinclude:: lamb2_plot_time.py
         :language: python
         :start-after: BEGIN LAMB2
         :end-before: END LAMB2

Reproduction of results from the book
-------------------------------------

.. figure:: lamb2.svg
   :align: center

   Reproduction of Fig. 7.4.6 in the book

-----------

.. figure:: lamb2_d1.svg
   :align: center

   Reproduction of Fig. 7.4.10 in the book

-----------

.. figure:: lamb2_d2.svg
   :align: center

   Reproduction of Fig. 7.4.11 in the book

-----------

.. figure:: lamb2_d3.svg
   :align: center

   Reproduction of Fig. 7.4.12 in the book

Comparison of frequency- and time-domain solutions
--------------------------------------------------

For Lamb's problem of the second kind, combinations of the first derivatives of the Green's
function with respect to source coordinates correspond to the EX, DD, DS, and SS
source terms in the frequency-domain solution. The comparison below uses results
convolved with a step function.

.. figure:: lamb2_compare_freq_time_source.svg
   :align: center

-----------

Because PyGRT's frequency-domain solution can calculate spatial derivatives of
the Green's function with respect to receiver coordinates, further comparisons
are possible. In the comparisons below, convolving the frequency-domain
solution with a step function greatly reduces the Gibbs effect of the Green's
function, while it remains pronounced for spatial derivatives. This is because
the theoretical derivation converts spatial-derivative terms into
time-derivative terms. For a clearer comparison, integrate the spatial-derivative
terms once more before plotting.

.. figure:: lamb2_compare_freq_time.svg
   :align: center

-----------

.. figure:: lamb2_compare_freq_time_z.svg
   :align: center

-----------

.. figure:: lamb2_compare_freq_time_r.svg
   :align: center

---------------

Following the approach in the book, we can also obtain the mixed second derivatives
of the Green's function for Lamb's problem of the second kind. They can be combined
into the displacement derivatives corresponding to the EX, DD, DS, and SS
sources in the frequency-domain solution. The comparison below integrates the
frequency-domain result once in time and removes low-frequency drift to reduce
Gibbs oscillations.

.. figure:: lamb2_compare_freq_time_mixed_r.svg
   :align: center

-----------

.. figure:: lamb2_compare_freq_time_mixed_z.svg
   :align: center

-----------
