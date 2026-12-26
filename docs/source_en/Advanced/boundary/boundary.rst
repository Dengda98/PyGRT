Boundary conditions at the top and bottom interfaces
====================================================

By default, the top interface of a one-dimensional layered model is a **free boundary**,
where the traction across the z plane is 0; the bottom interface is a **half-space**,
corresponding to the last line of the model file.

Since v0.15.0, **PyGRT** has supported setting the top and bottom interfaces to
**free boundaries, rigid boundaries, or half-spaces**. See
:doc:`/Formula/RT/boundary`
for the derivation and :doc:`/Gallery/ex16/ex16` for an example. To preserve the default
model input, the boundary conditions at the top and bottom interfaces are handled slightly
differently, as shown below.

.. figure:: plot_boundary.svg
    :align: center

The boundary conditions at the top and bottom interfaces can be set with the following options.

.. tabs::

    .. group-tab:: CLI

        See the **-B** option in the :doc:`/Module/greenfn` and :doc:`/Module/static_greenfn`
        modules.
         
    .. group-tab:: Python

        Boundary conditions can be set when creating :func:`PyModel1D() <pygrt.pymod.PyModel1D>`
        (as keyword arguments alongside ``grn`` / ``stgrn`` / ``modelpath``):

        + ``topbound:Literal['free', 'rigid', 'halfspace']`` top boundary condition
        + ``botbound:Literal['free', 'rigid', 'halfspace']`` bottom boundary condition
