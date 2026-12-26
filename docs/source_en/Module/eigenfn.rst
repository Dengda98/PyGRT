.. include:: common_OPTs.rst_


eigenfn
=================

Compute surface-wave eigenfunctions, energy integrals, group velocities, and sensitivity kernels from surface-wave dispersion results

Synopsis
--------

**grt eigenfn** 
|-C|\ *path*
[ |-F|\ *f1*\ [/\ *f2*][/\ *df*][**+p**] ]
[ |-N|\ [*n1*][/\ *n2*][/\ *dn*] ]
[ |-W|\ *path*\ [**+z**\ *z1*\ [/\ *z2/dz*]] ]
[ |-U|\ *path* ]
[ |-K|\ [**+c**\ *path*][**+u**\ *path*][**+x**\ *path*][**+z**\ *dz*][**+s**\ *shift*] ]
[ **-h** ]

Description
-----------

Using the phase-velocity dispersion results computed by the :doc:`eigenv` module, together with the embedded model and boundary conditions,
the :doc:`eigenfn` module computes eigenfunctions, energy integrals, group velocities, and sensitivity kernels.

If the dispersion file does not contain the GRT reference-layer indices *ciref*, the program constructs them as needed.
If this module will be run repeatedly, add **-I** when computing dispersion with the :doc:`eigenv` module to save the indices in advance and avoid rebuilding them.

The dependencies among these quantities are:

.. container:: small-mermaid

    .. mermaid::

        flowchart LR 

        V(["Phase-Velocity Dispersion<br/> (Eigenvalues)"])
        F(["Eigenfunctions"])
        E(["Energy Integrals"])
        G(["Group-Velocity Dispersion"])
        K(["Phase/Group-Velocity Sensitivity"])

        V --> F 
        F --> E 
        E --> G 
        E --> K

        classDef cmdcls fill:#f9f2d9,stroke:#e8d174,stroke-width:2px,color:#333;
        class V cmdcls

The :doc:`eigenfn` module normalizes eigenfunctions and energy integrals by the denominator in the surface-wave synthesis formula.
Let the unnormalized displacement–stress eigenfunctions be :math:`\mathbf{y}^{(0)}(z)`,
with corresponding energy integrals :math:`I_j^{(0)}` and horizontal wavenumber :math:`k`. The synthesis denominator is

.. math::

    D = \begin{cases}
        4 I_2^{(0)} - 2 I_3^{(0)}/k, & \text{Rayleigh}, \\
        4 I_2^{(0)},                 & \text{Love}.
    \end{cases}

The output eigenfunctions and energy integrals are, respectively,

.. math::

    \mathbf{y}(z) = \frac{\mathbf{y}^{(0)}(z)}{\sqrt{D}}, \qquad
    I_j = \frac{I_j^{(0)}}{D}, \quad j=1,2,3,4.

After normalization, the synthesis denominator is 1 at every dispersion point, allowing **direct comparison of eigenfunction amplitudes across mode orders and frequencies** on a common scale.

Results for all quantities are saved in the |NetCDF| grid format. The relevant options are listed below; see |yao2026p| for definitions of the formula symbols:

+ **Eigenfunctions**: |-W|
  
  Use ``ncdump -h`` to inspect the eigenfunction results. The output is similar to:

  ::

      netcdf egn_R {
      dimensions:
              freq = 1 ;
              freqmode = 11 ;
              mode = 11 ;
              z = 61 ;
              w = 8 ;
      variables:
              double freq(freq) ;
              int cnum(freq) ;
              int mode(mode) ;
              double z(z) ;
              double c(freqmode) ;
              double eigfn(freqmode, z, w) ;

      // global attributes:
                      :isRayl = 1 ;
      }

  .. grid:: 3
      :gutter: 2

      .. grid-item:: **Dimensions**
          :columns: auto 

          + ``freq`` - Number of frequency points
          + ``freqmode`` - Total number of dispersion points flattened across all frequencies;
            use ``cnum`` to recover which points belong to each frequency
          + ``mode`` - Number of modes in the output
          + ``z`` - Number of depth points
          + ``w`` - Number of eigenfunctions [#]_
      
      .. grid-item:: **Variables**
          :columns: auto 

          + ``freq`` - Frequency array (Hz)
          + ``cnum`` - Number of phase-velocity points at each frequency
          + ``mode`` - Mode orders (not necessarily starting from 0 after selection with |-N|).
            Dispersion points at frequency *i* correspond to the first ``cnum[i]`` entries of ``mode``
          + ``z`` - Depth array (km)
          + ``c`` - Phase velocity at each dispersion point (km/s)
          + ``eigfn`` - Eigenfunctions at different dispersion points and depths
      
      .. grid-item:: **Global attributes**
          :columns: auto 

          + ``isRayl`` - Whether the results are for Rayleigh waves

  .. [#] ``w = 8`` for Rayleigh waves, corresponding to
    :math:`\text{Re}[q],\text{Im}[q],\text{Re}[w],\text{Im}[w],\text{Re}[\sigma_R],\text{Im}[\sigma_R],\text{Re}[\tau_R],\text{Im}[\tau_R]`,
    ``w = 4`` for Love waves, corresponding to
    :math:`\text{Re}[v],\text{Im}[v],\text{Re}[\tau_L],\text{Im}[\tau_L]`

+ **Group-Velocity Dispersion**: |-U|

  Use ``ncdump -h`` to inspect the group-velocity dispersion results. The output is similar to:

  ::

      netcdf group_R {
      dimensions:
              freq = 1000 ;
              freqmode = 12345 ;
              mode = 20 ;
      variables:
              double freq(freq) ;
              int cnum(freq) ;
              int mode(mode) ;
              double c(freqmode) ;
              double u(freqmode) ;

      // global attributes:
                      :isRayl = 1 ;
      }

  .. grid:: 3
      :gutter: 2

      .. grid-item:: **Dimensions**
          :columns: auto 

          + ``freq`` - Number of frequency points
          + ``freqmode`` - Total number of dispersion points flattened across all frequencies;
            use ``cnum`` to recover which points belong to each frequency
          + ``mode`` - Number of modes in the output
      
      .. grid-item:: **Variables**
          :columns: auto 

          + ``freq`` - Frequency array (Hz)
          + ``cnum`` - Number of phase-velocity points at each frequency
          + ``mode`` - Mode orders (not necessarily starting from 0 after selection with |-N|).
            Dispersion points at frequency *i* correspond to the first ``cnum[i]`` entries of ``mode``
          + ``c`` - Phase velocity at each dispersion point (km/s)
          + ``u`` - Group velocity at each dispersion point (km/s)
      
      .. grid-item:: **Global attributes**
          :columns: auto 

          + ``isRayl`` - Whether the results are for Rayleigh waves

+ **Energy Integrals**: |-K|\ **+x**
  
  Use ``ncdump -h`` to inspect the energy-integral results. The output is similar to:

  ::

      netcdf egy_R {
      dimensions:
              freq = 500 ;
              freqmode = 500 ;
              mode = 1 ;
              e = 10 ;
      variables:
              double freq(freq) ;
              int cnum(freq) ;
              int mode(mode) ;
              double c(freqmode) ;
              double egyint(freqmode, e) ;

      // global attributes:
                      :isRayl = 1 ;
      }

  .. grid:: 3
      :gutter: 2

      .. grid-item:: **Dimensions**
          :columns: auto 

          + ``freq`` - Number of frequency points
          + ``freqmode`` - Total number of dispersion points flattened across all frequencies;
            use ``cnum`` to recover which points belong to each frequency
          + ``mode`` - Number of modes in the output
          + ``e`` - Number of energy integrals [#]_
      
      .. grid-item:: **Variables**
          :columns: auto 

          + ``freq`` - Frequency array (Hz)
          + ``cnum`` - Number of phase-velocity points at each frequency
          + ``mode`` - Mode orders (not necessarily starting from 0 after selection with |-N|).
            Dispersion points at frequency *i* correspond to the first ``cnum[i]`` entries of ``mode``
          + ``c`` - Phase velocity at each dispersion point (km/s)
          + ``egyint`` - Energy-integral results
      
      .. grid-item:: **Global attributes**
          :columns: auto 

          + ``isRayl`` - Whether the results are for Rayleigh waves

  .. [#] There are always 10 energy-integral results, corresponding to
      :math:`\text{Re}[I_1],\text{Im}[I_1],\text{Re}[I_2],\text{Im}[I_2],\text{Re}[I_3],\text{Im}[I_3],\text{Re}[I_4],\text{Im}[I_4],\text{Re}[\varepsilon],\text{Im}[\varepsilon]`,
      where :math:`\varepsilon = \omega^2 I_1 - k^2 I_2 + k I_3 - I_4` is a verification term for the energy integrals and should be very close to 0. For Love waves, :math:`I_3` is 0.

+ **Phase/Group-Velocity Sensitivity Kernels**: |-K|\ **+c** , |-K|\ **+u**

  Use ``ncdump -h`` to inspect the phase/group-velocity sensitivity kernels. The output is similar to:

  ::

      netcdf csens_R {
      dimensions:
              freq = 500 ;
              freqmode = 500 ;
              mode = 1 ;
              z = 31 ;
              k = 3 ;
      variables:
              double freq(freq) ;
              int cnum(freq) ;
              int mode(mode) ;
              double z(z) ;
              double c(freqmode) ;
              double csens(freqmode, z, k) ;

      // global attributes:
                      :isRayl = 1 ;
      }

  .. grid:: 3
      :gutter: 2

      .. grid-item:: **Dimensions**
          :columns: auto 

          + ``freq`` - Number of frequency points
          + ``freqmode`` - Total number of dispersion points flattened across all frequencies;
            use ``cnum`` to recover which points belong to each frequency
          + ``mode`` - Number of modes in the output
          + ``z`` - Number of depth points
          + ``k`` - Number of sensitivity kernels [#]_
      
      .. grid-item:: **Variables**
          :columns: auto 

          + ``freq`` - Frequency array (Hz)
          + ``cnum`` - Number of phase-velocity points at each frequency
          + ``mode`` - Mode orders (not necessarily starting from 0 after selection with |-N|).
            Dispersion points at frequency *i* correspond to the first ``cnum[i]`` entries of ``mode``
          + ``z`` - Depth array (km)

          For phase-velocity sensitivity kernels, the variables include:

          + ``c`` - Phase velocity at each dispersion point (km/s)
          + ``csens`` - Phase-velocity sensitivity kernels at different dispersion points and depths
          
          For group-velocity sensitivity kernels, the variables include:

          + ``u`` - Group velocity at each dispersion point (km/s)
          + ``usens`` - Group-velocity sensitivity kernels at different dispersion points and depths
      
      .. grid-item:: **Global attributes**
          :columns: auto 

          + ``isRayl`` - Whether the results are for Rayleigh waves

  .. [#] There are always 3 sensitivity kernels: the dimensionless partial derivatives of phase/group velocity with respect to :math:`\alpha,\beta,\rho`.
      For Love waves, the partial derivatives of phase/group velocity with respect to :math:`\alpha` are 0.

Required Arguments
------------------

.. include:: explain_-Ceigv.rst_


Optional Arguments
------------------

.. include:: explain_-Ffreqs.rst_

.. include:: explain_-Nmodes.rst_

.. _-W:

**-W**\ *path*\ [**+z**\ *z1*\ [/\ *z2/dz*]] 
    Compute eigenfunctions at different depths and write them to *path* in |NetCDF| format.
    The following uses of **+z** are supported:

    + If **+z** is omitted, eigenfunctions are computed at model-interface depths.
    + Negative depth samples are allowed when the top is a half-space; sampling stops at a finite bottom boundary.
    + **+z**\ *z1* - Single depth *z1*, in km
    + **+z**\ *z1/z2/dz* - Equally spaced depths from *z1* to *z2* with spacing *dz*, in km
    
.. _-U:

**-U**\ *path*
    Compute group-velocity dispersion corresponding to the phase-velocity dispersion and write it to *path* in |NetCDF| format.

.. _-K:

**-K**\ [**+c**\ *path*][**+u**\ *path*][**+x**\ *path*][**+z**\ *dz*][**+s**\ *shift*]
    Compute energy integrals and phase/group-velocity sensitivity kernels and write them to *path* in |NetCDF| format.

    + **+c**\ *path* - Output dimensionless phase-velocity sensitivity kernels
      :math:`\dfrac{\alpha}{c}\dfrac{\partial c}{\partial \alpha}, \dfrac{\beta}{c}\dfrac{\partial c}{\partial \beta}, \dfrac{\rho}{c}\dfrac{\partial c}{\partial \rho}`
    + **+u**\ *path* - Output dimensionless group-velocity sensitivity kernels
      :math:`\dfrac{\alpha}{U}\dfrac{\partial U}{\partial \alpha}, \dfrac{\beta}{U}\dfrac{\partial U}{\partial \beta}, \dfrac{\rho}{U}\dfrac{\partial U}{\partial \rho}`
    + **+x**\ *path* - Output energy integrals :math:`I_1,I_2,I_3,I_4`
      and the verification term :math:`\omega^2 I_1 - k^2 I_2 + k I_3 - I_4`
    + **+z**\ *dz* - Depth interval (km) used to compute energy integrals and phase/group-velocity sensitivity kernels,
      equivalent to first interpolating the layered model into a staircase model [use the model layer thicknesses directly].
    + **+s**\ *shift* - Positive frequency offset (Hz) for finite-difference group-velocity sensitivity kernels; requires **+u**\ *path*.
      By default, finite differences use existing frequencies. When specified, each frequency is shifted by *shift*, recomputed, and then used for finite differences.


.. include:: explain_-h.rst_


Examples
--------

+ :doc:`/Tutorial/modal/eigenfunction/eigenfunction`
