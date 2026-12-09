#!/bin/bash

set -euo pipefail

for wave in R L; do
    grt eigenv -Mocean -S${wave} -F0.01/6/0.01 -N -I -s -Cphase_${wave}.nc
    grt eigenfn -Cphase_${wave}.nc -F6 -N0/10 -Weigenfn_${wave}.nc+z0/30/0.01
done

python plot.py

cp dispersion.svg cover.svg
rm -f phase_R.nc phase_L.nc eigenfn_R.nc eigenfn_L.nc

ex=$(basename "$(pwd)")
rm -f "$ex.tar.gz"
cd .. && tar -czvf "${ex}.tar.gz" "${ex}" && mv "${ex}.tar.gz" "${ex}" && cd -
