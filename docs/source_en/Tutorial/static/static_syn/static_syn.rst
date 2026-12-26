Synthesize static displacements
===============================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`static_syn.tar.gz <static_syn.tar.gz>` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

The main Python method for synthesizing static displacements is
:meth:`static_syn() <pygrt.pymod.PyModel1D.static_syn>`;
on the command line, use the :doc:`/Module/static_syn` module.

Using the Green's functions computed in the previous section, we can synthesize static
displacements by specifying the **point-source focal mechanism** and **receiver positions**.
To simplify plotting, all examples below use ZNE components.
The target source depth, receiver depth, and source–receiver epicentral distance must be
within the library's range, but need not coincide with sampling nodes;
static synthesis performs linear interpolation automatically.
If only precomputed static Green's functions are used, specify just ``stgrn`` when constructing
:class:`~pygrt.pymod.PyModel1D`; there is no need to pass ``modelpath`` again:

.. literalinclude:: run.py
    :language: python
    :start-after: BEGIN REUSE STGRN
    :end-before: END REUSE STGRN


Specify a two-dimensional receiver grid
---------------------------------------
We can define a two-dimensional horizontal grid by setting northward and eastward coordinates,
and then compute static displacements at these regular grid points.

.. tabs::  

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN SYN GRID
            :end-before: END SYN GRID

        Specify the two-dimensional receiver grid with **-X/-Y**
        in the :doc:`/Module/static_syn` module.

    .. group-tab:: Python 

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN SYN GRID
            :end-before: END SYN GRID

        Specify the two-dimensional receiver grid with *norths/easts* in
        :meth:`static_syn() <pygrt.pymod.PyModel1D.static_syn>`.


.. figure:: syn_grid.svg
    :align: center

    Black arrows indicate horizontal displacement, and colors indicate vertical displacement


Specify arbitrary points
------------------------
We can also compute displacements at arbitrary points by providing a file containing
their coordinates. Its first three columns must be the northward coordinate, eastward
coordinate, and depth, respectively, all in km. Lines beginning with “#” are ignored.

This example uses a single strike-slip source, **-M33/90/0**.
For illustration, we uniformly distribute 72 receivers on a circle of radius 5 km
in the horizontal plane through the epicenter, then compute the static displacement
at each point. The file contents look approximately like this:

.. literalinclude:: rcv_head
    :language: text

.. tabs::

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN SYN POINTS
            :end-before: END SYN POINTS

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN SYN POINTS
            :end-before: END SYN POINTS

In real applications, point distributions differ (for example, displacements and derived
physical quantities are often needed along a fault trace), so the presentation should
be adapted accordingly.

.. figure:: syn_points.svg
    :align: center

    Black arrows indicate horizontal displacement, and colors indicate vertical displacement
