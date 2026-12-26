.. include:: common_OPTs.rst_


disp2asc
========

Convert surface-wave dispersion results in |NetCDF| format to an ASCII file


Synopsis
--------

**grt disp2asc** 
( |-C|\ *path* | |-U|\ *path* )
[ |-F|\ *f1*\ [/\ *f2*][/\ *df*][**+p**] ]
[ |-N|\ [*n1*][/\ *n2*][/\ *dn*] ]
[ **-h** ]

Description
-----------

The :doc:`disp2asc` module converts phase-velocity dispersion data from the :doc:`eigenv` module to a readable ASCII file.
Results are written to standard output in three columns::
    
    Frequency (Hz)    Mode    Phase velocity (km/s)

If the dispersion NetCDF file contains the variable *ciref* (GRT reference-layer index), it is output as a fourth column.

Group-velocity dispersion data computed with **-U** by the :doc:`eigenfn` module can also be converted, producing four columns::
    
    Frequency (Hz)    Mode    Phase velocity (km/s)    Group velocity (km/s)



Required Arguments
------------------

.. include:: explain_-Ceigv.rst_

.. _-U:

**-U**\ **path**
    Path to the group velocity dispersion results computed with **-U** by the :doc:`eigenfn` module.

.. warning::

    Exactly one of |-C| and |-U| must be specified.


Optional Arguments
------------------

.. include:: explain_-Ffreqs.rst_

.. include:: explain_-Nmodes.rst_

.. include:: explain_-h.rst_



Examples
--------

+ :doc:`/Tutorial/modal/eigenvalue/eigenvalue`
+ :doc:`/Tutorial/modal/eigenfunction/eigenfunction`
