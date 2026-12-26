Compute receiver functions
==========================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`receiver_function.tar.gz <receiver_function.tar.gz>` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

Using the same generalized reflection and transmission coefficient matrix method,
**PyGRT** can compute receiver functions at the free surface of a layered model
for a unit-amplitude incident plane P or SV wave.
Use the :doc:`/Module/rcvfn` module on the command line,
or :meth:`PyModel1D.rcvfn() <pygrt.pymod.PyModel1D.rcvfn>` in Python.
For details, see :doc:`/Formula/others/rcvfn`.

The following examples use this model file:

.. literalinclude:: mod1
    :language: text


To demonstrate two ways of specifying incident-wave parameters, we assume:

+ P incidence with a horizontal ray parameter of *p* = 0.03 s/km
+ SV incidence at an angle of 10° in the bottom half-space

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN CLI RCVFN
            :end-before: END CLI RCVFN

        Use **-W** to additionally output the Z/R responses.

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN PYTHON RCVFN
            :end-before: END PYTHON RCVFN

        Set ``write_components=True`` to additionally output the Z/R responses.

The output files are:

.. list-table::
    :header-rows: 1
    :widths: 20 30 45 40
    :align: center

    * - Incident wave
      - Receiver function
      - Additional output (if enabled)
      - Time-reference zero
    * - P
      - *P_rcvfn.sac*
      - *P_Z.sac*, *P_R.sac*
      - P-wave arrival
    * - SV
      - *S_rcvfn.sac*
      - *S_Z.sac*, *S_R.sac*
      - S-wave arrival

Each panel in the following figures is independently normalized by its maximum absolute
amplitude, solely to compare waveform shapes. Each figure has three rows showing
the receiver function followed by the Z/R responses.

.. figure:: P_rcvfn.svg
    :align: center

    Incident P wave

.. figure:: S_rcvfn.svg
    :align: center

    Incident SV wave
