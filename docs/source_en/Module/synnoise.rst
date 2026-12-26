.. include:: common_OPTs.rst_

synnoise
=================

Synthesize ZNE ambient-noise velocity records at stations from surface waves excited by random single-force sources

Synopsis
--------

**grt synnoise**
|-M|\ *model*
|-C|\ *sfile*
|-U|\ *rfile*
|-O|\ *dir*
[ |-R|\ *lat0/lon0* ]
[ |-N|\ [*n1*][/\ *n2*][/\ *dn*] ]
[ |-P|\ *nprocs* ]
[ **-s** ]
[ **-h** ]

Description
-----------

Given a layered model and source and station locations, automatically compute Rayleigh- and Love-wave Green's functions
and synthesize three-component ZNE ambient-noise velocity records in **cm/s**.
Sources are excited once each, in file order, at equal time intervals. The force direction and strength
are drawn at random from the specified ranges.
The same input and random seed reproduce the results.

The output SAC header fields **unused6** and **unused7** store the north and east coordinates of the station, respectively,
in **km**. Station depth is stored in the elevation field **stel** as **−1000 × depth**, in **m**.

Required Arguments
------------------

.. include:: explain_-M.rst_

.. _-C:

**-C**\ *sfile*
    Source file. The first five nonblank, noncomment lines must provide parameters in the following order; subsequent rows contain **ID north east depth**:

    .. code-block:: text

       FORCE_Z        -1 1
       FORCE_AZIMUTH  0 360
       STRENGTH       1e15 2e15
       INTERVAL       0.5
       SEED           0

       # ID     north    east   depth
       SRC001       0      -1     0.0
       SRC002       1       2     0.5

    - **FORCE_Z**: Range of the downward component of a unit force, restricted to **[−1, 1]**
    - **FORCE_AZIMUTH**: Horizontal angle range, clockwise from north in degrees, restricted to **[0, 360]**
    - **STRENGTH**: Nonnegative single-force strength range, in **dyne**
    - **INTERVAL**: Positive excitation interval between consecutive sources in seconds; the first source is excited at **0 s**
    - **SEED**: Random seed, a nonnegative integer

    For each of the three ranges, separate the minimum and maximum by a space; equal values specify a fixed value.
    In the example above, the force direction is drawn uniformly over the entire sphere, and the source strength uniformly within the specified range.
    Coordinates are north, east, and downward depth, in **km**; depth must be nonnegative.
    Blank lines and **#** comments are supported. IDs must be unique within the file.
    Sources whose excitation times reach or exceed the record length are skipped; waveforms extending past the record end are truncated.
    Single-force sources in fluid layers and zero horizontal source–station distances are not supported.

.. _-U:

**-U**\ *rfile*
    Station file. The first two nonblank, noncomment lines must provide parameters in the following order; subsequent rows contain **ID north east depth**:

    .. code-block:: text

       DT      0.1
       LENGTH  3600

       # ID     north    east   depth
       STA001       0       0     0.0
       STA002       0       1     0.5

    - **DT**: Positive sampling interval in seconds
    - **LENGTH**: Positive total record length in seconds; **LENGTH/DT** must be an integer

    The coordinate convention is the same as for |-C|. Blank lines and **#** comments are supported.
    IDs are used as output station directory names; they must be unique within the file and cannot contain path separators.

.. _-O:

**-O**\ *dir*
    An output directory that does not exist or is empty. The complete record for each station is saved as
    **dir/noise/{station_id}/Z.sac**, **N.sac**, and **E.sac**, starting at **0 s**.
    Also saved are a model copy, phase-velocity dispersion **phaseR.nc** and **phaseL.nc**,
    corresponding group-velocity dispersion **groupR.nc** and **groupL.nc**,
    information on the sources actually excited in **sources.info**, and a copy of the station file as **receivers.info**.

Input and output paths may contain only English letters, digits, and **_ . - / :**, with backslashes also allowed on Windows.

Optional Arguments
------------------

.. _-R:

**-R**\ *lat0/lon0*
    Latitude and longitude of the local coordinate origin, in degrees. Latitude must lie in **(−90, 90)** and longitude in **[−180, 180]**.
    The same local tangent-plane approximation as in the :doc:`xy2geo` module converts station north and east coordinates to latitude and longitude,
    which are written to **stla** and **stlo** in the SAC headers of the Z, N, and E components.
    If |-R| is omitted, these two header fields are undefined.

    For example, to use the same station latitude and longitude in synthetic and observed records,
    use the :doc:`geo2xy` module to convert observed station coordinates to **north** and **east** in km,
    and enter them in the |-U| station file. With the same |-R| reference point in both modules,
    the SAC headers of the synthetic records will contain the corresponding observed station latitude and longitude.

.. include:: explain_-Nmodes.rst_

.. _-P:

**-P**\ *nprocs*
    Number of parallel processes; all available cores are used by default.

.. include:: explain_-silent.rst_
.. include:: explain_-h.rst_


Examples
------------

+ :doc:`/Gallery/ex25/ex25`
