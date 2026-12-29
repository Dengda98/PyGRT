.. include:: common_OPTs.rst_


node2lay
========

Convert a model defined at depth nodes to homogeneous layers


Synopsis
--------

**grt node2lay**
|-N|\ *nodes*
|-H|\ *thickness*
[ |-D|\ *depth* ]
[ |-R|\ *radius* ]
[ **-h** ]


Description
-----------

A node specifies the material properties at a given depth. By default, the module
subdivides the original depth intervals without assuming a flat or spherical
geometry. Selecting a global 1D reference model does not trigger flattening.

Only with |-R| does the module treat the input as a **spherical node model**.
It first flattens the nodes, then subdivides the intervals between the flattened
nodes into homogeneous horizontal layers.

In both cases, the module divides each interval into layers of equal thickness
and linearly interpolates the material properties at each layer midpoint.

The module writes the model to standard output. The first line starts with # and lists
the column names and units. The first column gives the **depth to the
top of each layer (km)**, starting at zero. The remaining columns give the layer properties.
The last row gives the top depth and properties of the bottom half-space.

.. note::

    Both formats can list depth in the first column. In a **node model**, each row gives
    the properties at that depth. In a **homogeneous layer model** that lists layer-top
    depths, the properties apply throughout the layer starting at that depth.

    For example, suppose two consecutive rows give Vp values of 6 km/s at 10 km and
    8 km/s at 20 km. At 15 km, linear interpolation gives 7 km/s in the node model,
    while Vp remains 6 km/s in the layered model.


Required Arguments
------------------

.. _-N:

**-N**\ *nodes*
    Path to a node file or the name of a global 1D reference model
    (**prem**, **ak135**, **ak135f**, **iasp91**, case-insensitive).

    Each row gives the properties at one depth. Use four or six columns throughout::

        Depth(km)    Vp(km/s)    Vs(km/s)    Rho(g/cm^3)    [Qp]   [Qs]

    + **The first node must be at 0 km.** List the remaining nodes from shallowest to deepest.
    + **Discontinuities** require two rows at the same depth, first for the properties above
      the interface and then for those below. Use this pair at every fluid-solid interface.
    + **Quality factors** Qp and Qs may be omitted together. Both must be positive if given,
      except that Qs may be zero in fluids (Vs = 0).

    Lines starting with # are comments.

.. _-H:

**-H**\ *thickness*
    Maximum layer thickness (km). This limit determines how many equal layers to use
    between each pair of adjacent nodes. Layer thickness may vary from one interval
    to the next. For example, a 5 km limit divides a 13 km interval into three layers
    about 4.33 km thick each.


Optional Arguments
------------------

.. _-D:

**-D**\ *depth*
    Cutoff depth (km) in the original input model. By default, the full model is used.
    The module does not extrapolate beyond the last node.
    The half-space takes the properties at the cutoff, using the lower side at a discontinuity.

.. _-R:

**-R**\ *radius*
    Treat the input as a **spherical node model** of radius :math:`R` (km).
    Flatten the nodes before subdivision. The **last input node depth must not exceed
    the radius**.

    If the cutoff falls between nodes, the module
    first interpolates a node at the cutoff in the spherical node model, then flattens
    all retained nodes. The thickness limit |-H| applies **after flattening**.

    At depth :math:`d`, the ratio of the local radius to the sphere radius is
    :math:`\eta=(R-d)/R`. The subscript :math:`f` denotes the flattened values
    of depth, wave speeds and density.

    .. math::

        \begin{aligned}
        d_f     &= -R\ln\eta,             & \rho_f  &= \rho\,\eta^4, \\[6pt]
        V_{P,f} &= \frac{V_P}{\eta},      & V_{S,f} &= \frac{V_S}{\eta}.
        \end{aligned}

    Qp and Qs are unchanged. Apply the same depth transformation to source and receiver
    depths when using the output model.


Example
-------

Subdivide the **iasp91** global 1D reference model down to 800 km with a maximum layer thickness of 25 km.

.. gmtplot::
    :language: bash
    :show-code: true
    :width: 80%

    grt node2lay -Niasp91 -H25 -D800 > iasp91.mod

    # Mark the 410 and 660 km discontinuities
    cat > depth.txt <<'EOF'
    0   a
    100 a
    200 a
    300 a
    400 f
    410 ag
    500 a
    600 a
    660 ag
    700 a
    800 a
    EOF

    gmt begin iasp91 png
        gmt set MAP_FRAME_TYPE plain MAP_FRAME_PEN 0.8p FONT_ANNOT_PRIMARY 10p FONT_LABEL 12p MAP_GRID_PEN_PRIMARY 0.55p,gray60,-
        gmt basemap -R3/12/0/800 -JX13c/-8c -Bxa1f0.5+l"Velocity (km/s)" -Bycdepth.txt+l"Depth (km)" -BWSen
        gmt plot iasp91.mod -i1,0 -Ay -W1.6p,24/92/157 -l"V@-P@-"
        gmt plot iasp91.mod -i2,0 -Ay -W1.6p,199/84/37 -l"V@-S@-"
        gmt legend -DjTR+w2c+o0.25c
    gmt end
