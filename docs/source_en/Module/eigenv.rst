.. include:: common_OPTs.rst_


eigenv
=================

Compute surface-wave dispersion curves

Synopsis
--------

**grt eigenv** 
|-M|\ *model*
|-S|\ **R|L**
(
|-C|\ *path*
|-F|\ *f1*\ [/\ *f2/df*][**+p**]
|
|-X|\ *freq*\ [**+c**\ *cmin*/\ *cmax*][**+i**\ *iref*]
)
[ |-N|\ [*max_order*] ]
[ |-T|\ [**+t**\ *tol*][**+c**\ *cgap*][**+r**\ *thrd*][**+v**\ *vgap*][**+u**\ *dc*] ]
[ |-B|\ **f|F|r|R|h|H** ]
[ |-V|\ *cmin/cmax* ]
[ |-G| ]
[ |-I| ]
[ |-P|\ *nthreads* ]
[ **-s** ]
[ **-h** ]


Description
-----------

For a given layered-medium model and frequency, the secular function depends on phase velocity; its zeros give the phase velocities of the surface-wave modes at that frequency.
It is also called the dispersion function in some literature.
With finite boundaries at both ends, types R and L correspond to P-SV and SH guided waves in a plate, respectively.

The Fast Delta Matrix (FDM) secular function (|buchen1996|) is used by default.
Rayleigh-wave roots are found by adaptive sampling (|ars2026|), whereas Love-wave root-containing intervals are determined by counting displacement nodes using Sturm-Liouville theory.
Use |-G| to switch to the generalized reflection and transmission coefficient matrix (GRT) secular function.
Top and bottom boundary conditions are set by |-B| and automatically reused by the subsequent :doc:`eigenfn` and :doc:`modsum` modules.
Results are saved in the |NetCDF| grid format.
Inspecting the file with ``ncdump -h`` gives output similar to:
::

    netcdf phase_R {
    dimensions:
            freq = 500 ;
            freqmode = 13700 ;
            mode = 54 ;
            layer = 4 ;
            model_param = 6 ;
    variables:
            double freq(freq) ;
            int cnum(freq) ;
            int mode(mode) ;
            double model(layer, model_param) ;
            double c(freqmode) ;

    // global attributes:
                    :command = "grt eigenv -Mmod2 -SR -F0/5/0.01 -N -Cphase_R.nc" ;
                    :modelname = "mod2" ;
                    :isRayl = 1 ;
    }

.. grid:: 3
    :gutter: 4
    :margin: 3

    .. grid-item:: **Dimensions**
        :columns: auto 

        + ``freq`` - Number of frequency points
        + ``freqmode`` - Total number of dispersion points flattened across all frequencies;
          use ``cnum`` to recover which points belong to each frequency
        + ``mode`` - Number of modes in the output
        + ``layer`` - Number of model layers
        + ``model_param`` - Number of model-parameter columns (6: Thk, Va, Vb, Rho, Qa, Qb)
    
    .. grid-item:: **Variables**
        :columns: auto 

        + ``freq`` - Frequency array (Hz)
        + ``cnum`` - Number of phase-velocity points at each frequency
        + ``mode`` - Mode orders, written by this module as consecutive integers starting from 0.
          Dispersion points at frequency *i* correspond to the first ``cnum[i]`` entries of ``mode``
        + ``c`` - Phase velocity at each dispersion point (km/s)
        + ``ciref`` - GRT reference-layer index for each phase velocity; always saved for GRT root finding, and saved by the optimized algorithm when |-I| is used
        + ``model`` - Model matrix (Thk/Va/Vb/Rho/Qa/Qb)
    
    .. grid-item:: **Global attributes**
        :columns: auto 

        + ``command`` - Command that generated the file
        + ``modelname`` - Model filename
        + ``isRayl`` - Whether the results are for Rayleigh waves


Required Arguments
------------------

.. include:: explain_-M.rst_

.. include:: explain_-Ceigv.rst_

.. _-S:

**-S**\ **R|L**
    Compute **R**\ ayleigh- or **L**\ ove-wave dispersion.

.. _-F:

**-F**\ *f1*\ [/\ *f2/df*][**+p**]
    Specify the frequencies to compute using one of the following forms:

    + **-F**\ *f1* - Single frequency *f1*, in Hz
    + **-F**\ *f1/f2/df* - Equally spaced frequencies from *f1* to *f2* with spacing *df*, in Hz
    
    Append **+p** to either form above to interpret *f1,f2,df* as periods in seconds.
    For example, **-F**\ 0/10/2+p computes dispersion at periods of 2, 4, 6, 8, and 10 s.
    
    **Note:** When defining equally spaced frequencies with *f1/f2/df*, *f1=0* is allowed for convenience;
    the program automatically advances to the next frequency point (*df*).


Optional Arguments
------------------

.. _-N:

**-N**\ [*max_order*]
    Set the maximum mode order to compute; 0 is the fundamental mode.

    + Without **-N**, only the fundamental mode is computed by default, equivalent to **-N**\ *0*.
    + If *max_order* is omitted, i.e., only **-N** is given, as many modes as possible are computed.

.. _-X:

**-X**\ *freq*\ [**+c**\ *cmin*/\ *cmax*][**+i**\ *iref*]
    Output samples of the secular function at frequency *freq* Hz. Set the phase-velocity range with **+c** or |-V|; an automatic range is used if omitted.
    **+i** specifies the GRT reference layer *iref*, indexed from 0 in the original model, and requires |-G|.
    For Love waves separated by fluids, each solid segment is sampled from shallow to deep by default; **+i** restricts sampling to the segment containing that layer.
    **-X** cannot be combined with |-F| or |-C|. Standard output contains phase velocity, the real part of the function, and its imaginary part, in that order; the FDM imaginary column is zero.
    The sampling interval is controlled by the root-finding method; see |-T|.

.. _-T:

**-T**\ [**+t**\ *tol*][**+c**\ *cgap*][**+r**\ *thrd*][**+v**\ *vgap*][**+u**\ *dc*]
    Set root-finding parameters. The defaults suffice in most cases.

    + **+t**\ *tol* - Adaptive-sampling error threshold :math:`10^{-\it \text{tol}}`;
      the default is 2 for the FDM secular function and 3 for GRT. Love-wave search intervals are determined by zero counting by default.
    + **+c**\ *cgap* - Minimum phase-velocity spacing between adjacent zeros at the same frequency, :math:`10^{-\it \text{cgap}}` km/s;
      the default is 9 for FDM root finding and 7 for GRT.
    + **+r**\ *thrd* - Secular-function amplitude threshold for GRT root finding and reference-layer selection by |-I|,
      :math:`10^{-\it \text{thrd}}`, with a default of 4.
    + **+v**\ *vgap* - Minimum separation between a zero and a model velocity, :math:`10^{-\it \text{vgap}}` km/s;
      the default is 7; used only for GRT root finding.
    + **+u**\ *dc* - Use a fixed phase-velocity sampling interval of :math:`10^{-\it \text{dc}}` km/s;
      this also applies to |-X| output. For FDM root finding, both wave types use sign changes between adjacent grid samples to locate root-containing intervals.

.. include:: explain_-Bbound.rst_

The finite bottom boundary is at the top of the last model row. When the top is a half-space, the first-row thickness determines its interface depth with the next layer.

.. _-V:

**-V**\ *cmin/cmax*
    Set the phase-velocity search range in km/s, requiring :math:`0 \le cmin < cmax`.
    A range must be specified when both ends are free or rigid boundaries, except for Love waves in models containing fluids.
    In half-space models, the upper search limit is bounded by half-space wave speeds. For Love waves, only solid half-spaces connected to the solid segment constrain this limit.
    Cannot be combined with **-X+c**.

.. _-G:

**-G**
    Use the GRT secular function for root finding or sampling with |-X|.

.. _-I:

**-I**
    Construct GRT reference-layer indices and save them as variable *ciref* in the dispersion NetCDF file
    for subsequent use by the :doc:`eigenfn` and :doc:`modsum` modules, avoiding repeated construction.
    This only affects the optimized method; the GRT method always saves the indices.

.. include:: explain_-P.rst_
.. 
    
    The :doc:`eigenv` module uses OpenMP to automatically search dispersion results at different frequencies in parallel, improving computational efficiency.

.. include:: explain_-silent.rst_

.. include:: explain_-h.rst_


Examples
--------

+ :doc:`/Tutorial/modal/eigenvalue/eigenvalue`


References
------------

+ Buchen, P. W., and Ben-Hador, R. (1996). Free-mode surface-wave computations.
  Geophysical Journal International, 124(3), 869–887.
  doi: `10.1111/j.1365-246X.1996.tb05642.x <https://doi.org/10.1111/j.1365-246X.1996.tb05642.x>`_
