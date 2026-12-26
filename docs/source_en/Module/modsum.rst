.. include:: common_OPTs.rst_


modsum
=================

Compute surface-wave Green's functions by modal summation from surface-wave dispersion results

Synopsis
--------

**grt modsum** 
|-C|\ *path*
( |-D|\ *depsrc/deprcv* | **-Ds**\ *source* **-Dr**\ *receiver* )
|-R|\ *r1/r2/dr*\|\ *r1,r2,...*\|\ *file*
|-O|\ *outdir*
[ |-F|\ [*f1/f2*][**+l**\ *low*][**+h**\ *high*] ]
[ |-N|\ [*n1*][/\ *n2*][/\ *dn*] ]
[ |-W|\ *fac* ]
[ |-E|\ [**p**]\ *t0*\ [/*v0*] ]
[ |-P|\ *nthreads* ]
[ |-G|\ **e|v|h|s** ]
[ **-e** ]
[ **-h** ]


Description
-----------

Using the phase-velocity dispersion results computed by the :doc:`eigenv` module, together with the embedded model and boundary conditions,
the :doc:`modsum` module computes surface-wave Green's functions for different sources by modal summation.
The results are saved in exactly the same way as in the :doc:`greenfn` module.
A model file is also written in the root of *outdir*, using the model name stored in the dispersion results,
and the executed command is appended to ``{outdir}/command``.
The input dispersion must be computed by the :doc:`eigenv` module at equally spaced frequencies, which can be set with **-F0/fmax/df**.

If the dispersion file does not contain the GRT reference-layer indices *ciref*, the program constructs them as needed.
If this module will be run repeatedly, add **-I** when computing dispersion with the :doc:`eigenv` module to save the indices in advance and avoid rebuilding them.

Source and station depths can be specified as a single pair with **-D**, or as depth lists with paired **-Ds/-Dr** options.
See the **-Ds/-Dr** descriptions below for the syntax. The program computes each depth combination
and saves the results in the same directory structure as the :doc:`greenfn` module, without depth interpolation.

Required Arguments
------------------

.. include:: explain_-Ceigv.rst_

.. include:: explain_-D.rst_

.. include:: explain_-Dmulti.rst_

.. include:: explain_-R.rst_

.. include:: explain_-O.rst_


Optional Arguments
------------------

.. _-F:

**-F**\ [*f1/f2*][**+l**\ *low*][**+h**\ *high*]
    Specify the frequency band *[f1, f2]* and half-cosine tapers at both ends.

    + *f1* - Lower frequency limit (Hz) [-1]; -1 denotes zero frequency.
    + *f2* - Upper frequency limit (Hz) [-1]; -1 denotes the highest frequency in the input file.
    + **+l**\ *low* - Low-frequency taper width as a fraction of the selected bandwidth [0].
    + **+h**\ *high* - High-frequency taper width as a fraction of the selected bandwidth [0.05].

.. include:: explain_-Nmodes.rst_

.. _-W:

**-W**\ *fac*
    Frequency-domain interpolation factor [1], with the same meaning as **+n**\ *fac* in **-N** of the :doc:`greenfn` module.
    The highest frequency in the dispersion file is the original Nyquist frequency; during upsampling, its real part is split equally between positive and negative frequencies.

.. include:: explain_-E.rst_

.. include:: explain_-P.rst_

.. include:: explain_-G.rst_

.. include:: explain_-egrn.rst_

.. include:: explain_-h.rst_


Examples
--------

+ :doc:`/Tutorial/modal/surface_wave/surface_wave`
