.. include:: common_OPTs.rst_


greenfn
=======

Compute dynamic full-wave Green's functions using the generalized reflection and transmission coefficient matrix method

Synopsis
--------

**grt greenfn** 
|-M|\ *model*
( |-D|\ *depsrc/deprcv* | **-Ds**\ *source* **-Dr**\ *receiver* )
|-N|\ *nt/dt*\ [**+w**\ *zeta*][**+n**\ *fac*][**+f**]
|-R|\ *r1/r2/dr*\|\ *r1,r2,...*\|\ *file*
|-O|\ *outdir*
[ |-B|\ **f|F|r|R|h|H** ]
[ |-H|\ [*f1/f2*][**+l**\ *low*][**+h**\ *high*] ]
[ |-A|\ *tol* ]
[ |-K|\ [**+k**\ *k0*][**+s**\ *ampk*][**+v**\ *vmin*] ]
[ |-E|\ [**p**]\ *t0*\ [/*v0*] ]
[ |-P|\ *nthreads* ]
[ |-G|\ **e|v|h|s** ]
[ |-S|\ [*i1,i2,...*] ]
[ **-e** ]
[ **-s** ]
[ **-h** ]


Description
-----------

The :doc:`greenfn` module saves Green's function waveforms by epicentral distance *r* at
``{outdir}/{model}_{depsrc}_{deprcv}_{r}/{stype}.sac``,
where the supported Green's function types ``stype`` are listed in :ref:`grn_types`.
A copy of the model file is also retained in the root of *outdir* (named after the basename of the ``-M`` path),
and the executed command is appended to ``{outdir}/command``.

Source and receiver depths can be specified in two ways: **-D** sets a single depth pair; **-Ds** and
**-Dr** set depth lists separately. See **-Ds/-Dr** below for the syntax, which supports comma-separated lists,
uniformly spaced ranges, and files containing one value per line. With lists, each combination of source and
receiver depths is computed separately, and results use the directory format shown above.

Green's function units for the different sources are:

+ Explosion source:  :math:`10^{-20} \, \frac{\text{cm}}{\text{dyne} \cdot \text{cm}}`  
+ Single-force source:  :math:`10^{-15} \, \frac{\text{cm}}{\text{dyne}}`
+ Shear source:  :math:`10^{-20} \, \frac{\text{cm}}{\text{dyne} \cdot \text{cm}}`



Required Arguments
------------------

.. include:: explain_-M.rst_

.. include:: explain_-D.rst_

.. include:: explain_-Dmulti.rst_

.. include:: explain_-Nnt.rst_

.. include:: explain_-R.rst_

.. include:: explain_-O.rst_


Optional Arguments
------------------

.. include:: explain_-Bbound.rst_

.. _-H:

**-H**\ [*f1/f2*][**+l**\ *low*][**+h**\ *high*]
    Specify the frequency band *[f1, f2]* and half-cosine tapers at both ends.

    + *f1* - Lower frequency limit (Hz) [-1]; -1 denotes zero frequency.
    + *f2* - Upper frequency limit (Hz) [-1]; -1 denotes the original Nyquist frequency specified by |-N|.
    + **+l**\ *low* - Low-frequency taper width as a fraction of the selected bandwidth [0].
    + **+h**\ *high* - High-frequency taper width as a fraction of the selected bandwidth [0.05].

.. _-A:

**-A**\ *tol*
    Tolerance for adaptive sampling [1e-3]. A smaller tolerance requires more accurate kernel interpolation.

.. _-K:

**-K**\ [**+k**\ *k0*][**+s**\ *ampk*][**+v**\ *vmin*]
    The upper limit of wavenumber integration is

    .. math::

        k_{\max} = \sqrt{\left(\frac{k_0\pi}{h_s}\right)^2
                       + \left(\frac{\textit{<ampk>}\,\omega}{v_{\min}}\right)^2}

    where :math:`h_s=\max(|\mathrm{depsrc}-\mathrm{deprcv}|, 0.1)` km and :math:`\omega=2\pi f` is the angular frequency.

    + **+k**\ *k0* - Coefficient of the zero-frequency term; must be nonnegative [50.0].
    + **+s**\ *ampk* - Amplification factor for the frequency-dependent term; must be nonnegative [2.0].
    + **+v**\ *vmin* - Reference minimum velocity (km/s); must be greater than 0.
      Defaults to :math:`\max{(\min\limits_{i} (\alpha_i \cup \beta_i), 0.1)}` km/s.

.. include:: explain_-E.rst_

.. include:: explain_-P.rst_

.. include:: explain_-G.rst_

.. _-S:

**-S**\ [*i1,i2,...*]
    Save kernels sampled during wavenumber integration at the specified frequency indices, with one file per frequency:
    ``{outdir}_grtstats/{model}_{depsrc}_{deprcv}/K_{iw}_{freq}``.
    Indices start at 0 and cannot exceed half of *nt*. Separate multiple indices with commas, e.g., **-S1,2**.
    If indices are omitted, all frequencies used in the calculation are saved.
    Use the :doc:`/Module/ker2asc` module to convert the files to text. This option is ignored for multiple depths.
    
    With **-e**, save partial derivatives of the kernels with respect to :math:`z` instead.

.. include:: explain_-egrn.rst_

.. include:: explain_-silent.rst_

.. include:: explain_-h.rst_


Examples
--------

+ :doc:`/Tutorial/dynamic/gfunc/gfunc`
