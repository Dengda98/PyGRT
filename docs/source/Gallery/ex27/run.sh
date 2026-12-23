#!/bin/bash

set -euo pipefail

for wave in R L; do
    grt eigenv -Mocean -S${wave} -F0/5.2/0.005 -N -I -s -Cphase_${wave}.nc
    grt eigenfn -Cphase_${wave}.nc -F5 -N -Weigenfn_${wave}.nc+z0/3/0.0025
done

python plot.py

cp eigenfunctions.svg cover.svg
rm -f phase_R.nc phase_L.nc eigenfn_R.nc eigenfn_L.nc

ex=$(basename "$(pwd)")
rm -f "$ex.tar.gz"
cd .. && tar -czvf "${ex}.tar.gz" "${ex}" && mv "${ex}.tar.gz" "${ex}" && cd -
