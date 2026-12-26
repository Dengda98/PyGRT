
.. include:: common_OPTs.rst_


ker2asc
=======

Convert a binary kernel file to ASCII text


Synopsis
--------

**grt ker2asc** *kernelfile* [ **-h** ]


Description
-----------

Results are written to standard output. The meaning of the first column is determined by the filename.

+ Files beginning with **K** are output by the :doc:`greenfn` or :doc:`static_greenfn` module; the first column is wavenumber *k*.
+ Files beginning with **C** are output by the :doc:`kernel` module; the first column is phase velocity *c*.

Each subsequent pair of columns contains the real and imaginary parts of one kernel.
In the header, **EX_q** denotes :math:`q_0` for an explosion source. Component definitions are given in :doc:`/Tutorial/dynamic/gfunc/gfunc`.

Examples
--------

The following example converts a 5 Hz kernel file output by the :doc:`greenfn` module to text,
then uses |GMT| to plot discrete samples of the real and imaginary parts of **EX_q**. Only wavenumbers of 0–20 rad/km are shown.

.. gmtplot::

    # Example model
    cat > mod <<EOF
    0.0  4.0 2.7 2.5
    EOF

    grt greenfn -Mmod -D0/0 -N500/0.02 -OGRN -R10 -H5/5 -S50
    grt ker2asc GRN_grtstats/mod_0_0/K_0050_5.00000e+00 > stats

    gmt begin test png
        gmt plot stats -R0/20/-40/25 -JX12c/5c -Bxa5g5+l"k (rad/km)" -Bya10g10 -BWSen -i0,1 -Sc0.05c -Gblue -l"Real"
        gmt plot stats -i0,2 -Sc0.05c -Gorangered -l"Imag"
        gmt legend -DjTL+w2c+o0.1c -F+gwhite+c0.2p+p1p
    gmt end show
