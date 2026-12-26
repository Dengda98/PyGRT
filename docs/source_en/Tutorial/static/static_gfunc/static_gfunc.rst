Compute static Green's functions
================================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`static_gfunc.tar.gz <static_gfunc.tar.gz>` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

The main Python method for computing static Green's functions is
:meth:`static_greenfn() <pygrt.pymod.PyModel1D.static_greenfn>`;
on the command line, use the :doc:`/Module/static_greenfn` module.

We recommend reading :doc:`/Tutorial/dynamic/gfunc/gfunc` first.
The static and dynamic cases use the same computational method, but differ in the details
of the derivation; see |yao2026p|.

For both dynamic and static solutions, once the model, source depth, and field-point depth
are fixed, Green's functions depend only on epicentral distance.
When building a static Green's function library, a one-dimensional sequence of epicentral
distances is usually specified directly, using ``dists`` in the Python interface
or **-R** in the :command:`grt` module. This is the usual way to build such a library.


Example program
---------------

Consider the :file:`milrow` model with a source depth of 2 km and a receiver at the surface.

.. tabs::  

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN GRN
            :end-before: END GRN

        The results are saved in a |NetCDF| file. Use ``ncdump -h`` as shown below to inspect
        basic file information. The output file retains the two horizontal dimensions
        ``north`` and ``east`` for compatibility.

        .. literalinclude:: grn_head
            :language: text


    .. group-tab:: Python 

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN GRN
            :end-before: END GRN

        Results are written to the NetCDF file specified by ``stgrn=`` when constructing
        :class:`~pygrt.pymod.PyModel1D`. To read them back, call
        :func:`pygrt.io.read_nc_variables`, which returns a ``{variable_name: array}`` dictionary.
        For complete dimension and attribute information, use :func:`pygrt.io.read_nc`.
