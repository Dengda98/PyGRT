#!/bin/bash
set -euo pipefail

# BEGIN LIBRARY
# Use -F in eigenv to set evenly spaced frequencies for the inverse Fourier transform in modsum
grt eigenv -Mmilrow -F0/1/0.02 -SR -N -Cphase_R.nc
grt eigenv -Mmilrow -F0/1/0.02 -SL -N -Cphase_L.nc

# Compute all combinations of source depth, station depth, and epicentral distance
grt modsum -Cphase_R.nc -Ds2,4 -Dr0,2 -R80,100,120 -N0 -OGRN -W4
grt modsum -Cphase_L.nc -Ds2,4 -Dr0,2 -R80,100,120 -N0 -OGRN -W4
# END LIBRARY

python run.py

# Archive the page, input files, scripts, and results
rm -f *.tar.gz
example=$(basename "$PWD")
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" "${example}.tar.gz"

# Remove the results after archiving to save disk space
rm -rf GRN* phase_*.nc
