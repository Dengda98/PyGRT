#!/bin/bash
set -euo pipefail

# BEGIN DISPERSION
# Calculate Rayleigh-wave dispersion
grt eigenv -Mmod2 -SR -F0/5/0.01 -N -Cphase_R.nc
# Calculate Love-wave dispersion
grt eigenv -Mmod2 -SL -F0/5/0.01 -N -Cphase_L.nc
# END DISPERSION

# BEGIN SECFUNC GRT
# Sample both GRT secular functions on a uniform grid for plotting
grt eigenv -Mmod2 -SR -G -X1+c3.0/4.7+i0 -T+u4 > secfunc_GRT_R
grt eigenv -Mmod2 -SL -G -X1+c3.0/4.7+i0 -T+u4 > secfunc_GRT_L
# END SECFUNC GRT

# BEGIN SECFUNC FDM
# Sample both FDM secular functions on a uniform grid for plotting
grt eigenv -Mmod2 -SR -X1+c3.0/4.7 -T+u4 > secfunc_FDM_R
grt eigenv -Mmod2 -SL -X1+c3.0/4.7 -T+u4 > secfunc_FDM_L
# END SECFUNC FDM

python run.py
python plot_dispersion.py
python plot_secfunc.py

# Archive the page, input files, scripts, and results
rm -f *.tar.gz
example=$(basename "$PWD")
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" "${example}.tar.gz"

# Remove the results after archiving to save disk space
rm -f *.nc secfunc_*
