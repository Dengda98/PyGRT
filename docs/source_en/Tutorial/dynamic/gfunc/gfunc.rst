Compute dynamic Green's functions
=================================

.. admonition:: Download the examples for this page
    :class: tip

    :download:`gfunc.tar.gz <gfunc.tar.gz>` |
    After extracting the archive, enter the example directory and run ``bash run.sh``
    to reproduce the examples on this page.

The main Python method for computing dynamic Green's functions is
:meth:`greenfn() <pygrt.pymod.PyModel1D.greenfn>`; on the command line, use the
:doc:`/Module/greenfn` module.

The figure below shows the component labels used in **PyGRT** output and the positive
direction of each component.

.. figure:: coord.svg
   :align: center

.. _warning_C_python_Z_direction:
.. warning::
   
   **The Z component defined in the derivation points in the opposite direction to the Z
   component output by C/Python**. A coordinate system with Z positive downward is more
   convenient for deriving formulas for a **semi-infinite horizontally layered homogeneous
   medium**. The Z component is negated for output, because a positive-upward Z axis agrees
   with that used in current observational data and is more convenient for subsequent processing.

   Unless otherwise stated (for example, when describing focal mechanisms), **positive Z
   points upward in the output**. Normal use of **PyGRT** generally
   does not involve the underlying implementation; this distinction is made only when
   discussing internal code details and formula derivations.


Example program
---------------

Compute Green's functions for the :file:`milrow` model with a source depth of 2 km,
receivers at the surface, and epicentral distances of 5 km, 8 km, and 10 km,
using 500 samples at a sampling interval of 0.02 s.

.. tabs::  

    .. group-tab:: CLI

        .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN GRN
            :end-before: END GRN

        Green's functions for different source depths, receiver depths, and epicentral distances
        are saved in SAC format under :rst:dir:`GRN/milrow_{depsrc}_{deprcv}_{dist}/`.
        The output root directory also contains a copy of the model file (using its basename)
        and a ``command`` record.

        Basic information, including the material properties at the source and receiver,
        is stored in SAC header variables. In particular, :c:var:`t0` and :c:var:`t1` are
        the first P and S arrival times, respectively. Unless other
        parameters are set, the program uses 0 (the source origin time) as the reference time,
        so these values are equivalent to travel times.

        + The :doc:`/Module/travt` module can recompute first-arrival travel times.

         .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN grt.travt
            :end-before: END grt.travt

         The command prints the travel times to the terminal.

         .. literalinclude:: travt
            :language: text 

        + If SAC is not installed, you can read the generated SAC data using Python's ObsPy
          library, or temporarily convert SAC files to text files as shown below using the
          :doc:`/Module/sac2asc` module:

         .. literalinclude:: run.sh
            :language: bash
            :start-after: BEGIN grt.sac2asc
            :end-before: END grt.sac2asc

         The output text file is shown below. Its two columns contain time and amplitude.
         This output retains only waveform information, not the header variables in the SAC file.

         .. literalinclude:: HFZ_head
            :language: text

    .. group-tab:: Python

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN GRN
            :end-before: END GRN

        Green's functions are written to the root directory specified by ``grn=`` when
        constructing :class:`~pygrt.pymod.PyModel1D`. A copy of the model file (with the same
        basename as ``-M``) is also retained there for subsequent use.

        To read the results back, use ObsPy's ``read``. :class:`Trace.stats.sac` stores the
        SAC header variables, consistent with the output of the :command:`grt` command.

        .. literalinclude:: run.py
            :language: python
            :start-after: BEGIN READ GRN
            :end-before: END READ GRN

If the time-window length nt\*dt is too short to contain the effective signal, or the window
is long enough but the time delay is unsuitable, the output waveforms will be aliased.
Adjust the relevant parameters in that case.

.. note:: 
   
   Units of the computed Green's functions:

   + Explosion source: :math:`10^{-20} \, \frac{\text{cm}}{\text{dyne} \cdot \text{cm}}`  
   + Single-force source: :math:`10^{-15} \, \frac{\text{cm}}{\text{dyne}}`
   + Shear source: :math:`10^{-20} \, \frac{\text{cm}}{\text{dyne} \cdot \text{cm}}`


Wavenumber integration
----------------------

Green's-function spectra can be expressed as integrals of the form

.. math::

   P_m(\omega) = \int_0^\infty F_m(k, \omega) J_m(kr) k\,\mathrm{d}k.

Here, :math:`k` is the horizontal wavenumber, :math:`r` is the epicentral distance, and
:math:`J_m` is the Bessel function of the first kind of order :math:`m`.
For a given medium model, source type, and source and receiver depths, the kernel
:math:`F_m(k,\omega)` is independent of epicentral distance.


Integral forms
--------------

Deriving the formulas by constructing wave functions in a surface-vector-harmonic coordinate
system gives the three-component Green's-function spectra
:math:`W_m(\omega), Q_m(\omega), V_m(\omega)` (vertical, radial, and tangential, respectively) as

.. math:: 

   \left\{
   \begin{aligned}
   W_m(\omega) &= \int_0^\infty w_m J_m(kr)kdk  \\
   Q_m(\omega) &= \int_0^\infty (q_m J_m^{\prime}(kr) - v_m \frac{m}{kr} J_m(kr)) kdk  \\
   V_m(\omega) &= \int_0^\infty (q_m \frac{m}{kr} J_m(kr) - v_m  J_m^{\prime}(kr)) kdk 
   \end{aligned}
   \right.

.. note:: 

    When deriving these formulas for the first time, the imaginary unit :math:`i` and the
    signs in the formulas may seem puzzling. The convention here combines :math:`i` with
    the directional factor :math:`e^{im\theta}`. Thus, when synthesizing seismograms later,
    you will find that, for orders :math:`m=0,1,2`, the partial derivatives of the directional
    factors of :math:`W_m, Q_m` with respect to :math:`(m\theta)` are the directional factors
    of :math:`V_m`.


These formulas come from Eq. (5.6.22) of |yao2026p|, with orders :math:`m=0,1,2`.
The kernels :math:`q_m,w_m,v_m` are obtained using the generalized reflection and transmission
coefficient matrix method (**GRTM**). When the source is deeper than the receiver, the following
formulas apply (similar formulas apply when the source is shallower and are not shown here).

.. math:: 
   \begin{aligned}
   \begin{bmatrix} q_m \\ w_m \end{bmatrix} &= 
   \mathbf{R}_{EV}(z_R) \left(\mathbf{I} - \mathbf{R}_D^{RS}\mathbf{R}_U^{FR}\right)^{-1} \mathbf{T}_U^{RS} 
   \left(\mathbf{I} - \mathbf{R}_D^{SL}\mathbf{R}_U^{FS}\right)^{-1}
   \left[
      \mathbf{R}_D^{SL} \begin{pmatrix} P_m^+ \\ SV_m^+ \end{pmatrix} + \begin{pmatrix} P_m^- \\ SV_m^- \end{pmatrix}
   \right] \\
   v_m &= R_{EV,L}(z_R) \left(I - R_{D,L}^{RS}R_{U,L}^{FR}\right)^{-1} T_{U,L}^{RS} 
   \left(I - R_{D,L}^{SL}R_{U,L}^{FS}\right)^{-1}
   \left[ R_{D,L}^{SL} SH_m^+ + SH_m^- \right]
   \end{aligned}


According to the orders and combinations of Bessel functions, the integrals above can be
divided into four types (:math:`p=0,1,2,3`). When :math:`m=0`, :math:`v_0=0`,
so only two types need to be considered.

+ :math:`m=0`  [#]_

.. math:: 

   \left\{
   \begin{aligned}
   p=0 & \rightarrow - \int q_0(k, \omega) J_1(kr)kdk \\
   p=2 & \rightarrow   \int w_0(k, \omega) J_0(kr)kdk
   \end{aligned}
   \right.


+ :math:`m=1,2` 

.. math:: 

   \left\{
   \begin{aligned}
   p=0 & \rightarrow   \int q_m(k, \omega) J_{m-1}(kr)kdk \\
   p=1 & \rightarrow - \int (q_m(k, \omega) + v_m(k, \omega)) \frac{m}{kr} J_m(kr)kdk \\
   p=2 & \rightarrow   \int w_m(k, \omega) J_m(kr)kdk \\
   p=3 & \rightarrow - \int v_m(k, \omega) J_{m-1}(kr)kdk
   \end{aligned}
   \right.


.. [#] Thanks to Dr. Chaoqiang Xi (`@xichaoqiang <https://github.com/xichaoqiang>`_) for the correction.


.. _grn_types:

Types of Green's functions
--------------------------

The program outputs 15 Green's functions (you may also select which source types to output),
but not every order and integral type exists for every source type. The names of the 15
Green's functions, together with their orders and integral types defined above, are:

+----------+-------------------------------------------+--------------+----------------------+
| **Name** | **Green's-function type**                 | **Order**    | **Integral type**    |
+----------+-------------------------------------------+--------------+----------------------+
| EXZ      | Explosion source, Z component             | :math:`m=0`  | :math:`p=2`          |
+----------+-------------------------------------------+--------------+----------------------+
| EXR      | Explosion source, R component             | :math:`m=0`  | :math:`p=0`          |
+----------+-------------------------------------------+--------------+----------------------+
| VFZ      | Downward vertical force, Z component      | :math:`m=0`  | :math:`p=2`          |
+----------+-------------------------------------------+--------------+----------------------+
| VFR      | Downward vertical force, R component      | :math:`m=0`  | :math:`p=0`          |
+----------+-------------------------------------------+--------------+----------------------+
| HFZ      | Horizontal force, Z component             | :math:`m=1`  | :math:`p=2`          |
+----------+-------------------------------------------+--------------+----------------------+
| HFR      | Horizontal force, R component             | :math:`m=1`  | :math:`(p=0)+(p=1)`  |
+----------+-------------------------------------------+--------------+----------------------+
| HFT      | Horizontal force, T component             | :math:`m=1`  | :math:`-(p=1)+(p=3)` |
+----------+-------------------------------------------+--------------+----------------------+
| DDZ      | Dip-slip, dip 45°, Z component            | :math:`m=0`  | :math:`p=2`          |
+----------+-------------------------------------------+--------------+----------------------+
| DDR      | Dip-slip, dip 45°, R component            | :math:`m=0`  | :math:`p=0`          |
+----------+-------------------------------------------+--------------+----------------------+
| DSZ      | Dip-slip, dip 90°, Z component            | :math:`m=1`  | :math:`p=2`          |
+----------+-------------------------------------------+--------------+----------------------+
| DSR      | Dip-slip, dip 90°, R component            | :math:`m=1`  | :math:`(p=0)+(p=1)`  |
+----------+-------------------------------------------+--------------+----------------------+
| DST      | Dip-slip, dip 90°, T component            | :math:`m=1`  | :math:`-(p=1)+(p=3)` |
+----------+-------------------------------------------+--------------+----------------------+
| SSZ      | Strike-slip, dip 90°, Z component         | :math:`m=2`  | :math:`p=2`          |
+----------+-------------------------------------------+--------------+----------------------+
| SSR      | Strike-slip, dip 90°, R component         | :math:`m=2`  | :math:`(p=0)+(p=1)`  |
+----------+-------------------------------------------+--------------+----------------------+
| SST      | Strike-slip, dip 90°, T component         | :math:`m=2`  | :math:`-(p=1)+(p=3)` |
+----------+-------------------------------------------+--------------+----------------------+
