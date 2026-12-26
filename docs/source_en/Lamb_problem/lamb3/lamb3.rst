Lamb's problem (Type III)
=========================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`lamb3.tar.gz` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

In Lamb's problem of the third kind, both the source and observation point are
located inside the half-space.

.. tabs::

   .. group-tab:: CLI

      The :command:`grt` command provides the :doc:`/Module/lamb3` module for
      solving Lamb's problem of the third kind.

      .. literalinclude:: run.sh
         :language: bash
         :start-after: BEGIN LAMB3
         :end-before: END LAMB3

      Redirect the result to *lamb3.txt*. Its format is shown below: it records
      dimensionless time :math:`\bar{t}` and the dimensionless Green's function
      :math:`G_{ij}`, representing the displacement excited by a force in
      direction :math:`j` and recorded in direction :math:`i`.

      .. literalinclude:: head_lamb3
         :language: text

      More output can be obtained by specifying **-S**:

      + First spatial derivative with respect to the source coordinates
        :math:`G_{ij,k'}`, namely :math:`\dfrac{\partial G_{ij}}{\partial x'_{k'}}`

      .. literalinclude:: head_lamb3_source
         :language: text

      + First spatial derivative with respect to the receiver coordinates
        :math:`G_{ij,k}`, namely :math:`\dfrac{\partial G_{ij}}{\partial x_k}`

      .. literalinclude:: head_lamb3_receiver
         :language: text

      + Second mixed derivative with respect to receiver and source coordinates
        :math:`G_{ij,k,k'}`, namely
        :math:`\dfrac{\partial^2 G_{ij}}{\partial x_k \partial x'_{k'}}`

      .. literalinclude:: head_lamb3_mixed
         :language: text

   .. group-tab:: Python

      Python provides the :func:`lamb3() <pygrt.analytic.lamb3>` function,
      which directly returns four arrays, ``G, Gs, Gr, Grs``, representing the
      Green's function, source first spatial derivative, receiver first spatial
      derivative, and mixed second spatial derivative, respectively.

      .. literalinclude:: lamb3_plot_time.py
         :language: python
         :start-after: BEGIN LAMB3
         :end-before: END LAMB3

Reproduction of results from the book
-------------------------------------

.. figure:: lamb3_0.1.svg
   :align: center

   Reproduction of Fig. 8.4.10 in the book

-----------

.. figure:: lamb3_1.0.svg
   :align: center

   Reproduction of Fig. 8.4.11 in the book

-----------

.. figure:: lamb3_5.0.svg
   :align: center

   Reproduction of Fig. 8.4.12 in the book

-----------

.. figure:: lamb3_d1_0.1.svg
   :align: center

   Reproduction of Fig. 8.4.16 in the book

-----------

.. figure:: lamb3_d2_0.1.svg
   :align: center

   Reproduction of Fig. 8.4.17 in the book

-----------

.. figure:: lamb3_d3_0.1.svg
   :align: center

   Reproduction of Fig. 8.4.18 in the book

-----------

.. figure:: lamb3_d1_1.0.svg
   :align: center

   Reproduction of Fig. 8.4.19 in the book

-----------

.. figure:: lamb3_d2_1.0.svg
   :align: center

   Reproduction of Fig. 8.4.20 in the book

-----------

.. figure:: lamb3_d3_1.0.svg
   :align: center

   Reproduction of Fig. 8.4.21 in the book

-----------

.. figure:: lamb3_d1_5.0.svg
   :align: center

   Reproduction of Fig. 8.4.22 in the book

-----------

.. figure:: lamb3_d2_5.0.svg
   :align: center

   Reproduction of Fig. 8.4.23 in the book

-----------

.. figure:: lamb3_d3_5.0.svg
   :align: center

   Reproduction of Fig. 8.4.24 in the book

Comparison of frequency- and time-domain solutions
--------------------------------------------------

For Lamb's problem of the third kind, combinations of the first derivatives of the Green's
function with respect to source coordinates correspond to the EX, DD, DS, and SS
source terms in the frequency-domain solution. The comparison below uses results
convolved with a step function.

.. figure:: lamb3_compare_freq_time_source.svg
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

.. figure:: lamb3_compare_freq_time.svg
   :align: center

-----------

.. figure:: lamb3_compare_freq_time_z.svg
   :align: center

-----------

.. figure:: lamb3_compare_freq_time_r.svg
   :align: center

-----------

Following the approach in the book, we can also obtain the mixed second derivatives
of the Green's function for Lamb's problem of the third kind. They can be combined
into the displacement derivatives corresponding to the EX, DD, DS, and SS
sources in the frequency-domain solution. The comparison below integrates the
frequency-domain result once in time and removes low-frequency drift to reduce
Gibbs oscillations.

.. figure:: lamb3_compare_freq_time_mixed_r.svg
   :align: center

-----------

.. figure:: lamb3_compare_freq_time_mixed_z.svg
   :align: center

-----------
