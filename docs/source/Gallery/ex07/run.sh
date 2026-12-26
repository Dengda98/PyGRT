#!/bin/bash 

set -euo pipefail

rm -rf GRN GRN_Rayleigh phase_R.nc *.svg *.tar.gz

# Array of epicentral distances
# Write the distances to a file
seq -f "%.2f" 0.5 0.01 1.5 > dists

# Both the source and the station are at the surface
depsrc=0
deprcv=0

# Time window
nt=800
dt=0.02  # 50Hz

modname="mod"
out="GRN"

# Compute full-wave Green's functions for a vertical force
grt greenfn -M${modname} -O${out} -N${nt}/${dt} -D${depsrc}/${deprcv} -Rdists -Gv

# Sum Rayleigh modes using the full-wave frequency spacing 1/(nt*dt) and maximum frequency 1/(2*dt)
grt eigenv -M${modname} -SR -F0/25/0.0625 -N -Cphase_R.nc
grt modsum -Cphase_R.nc -OGRN_Rayleigh -D${depsrc}/${deprcv} -Rdists -Gv -N

python plot.py

cp multi_traces.svg cover.svg

ex=$(basename $(pwd))
cd .. && tar -czvf ${ex}.tar.gz ${ex} && mv ${ex}.tar.gz ${ex} && cd -

rm -rf GRN GRN_Rayleigh phase_R.nc dists
