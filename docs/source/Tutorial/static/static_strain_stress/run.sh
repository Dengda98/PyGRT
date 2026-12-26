#!/bin/bash

set -euo pipefail

# BEGIN
depsrc=2
deprcv=0

x1=-3
x2=3
dx=0.15

y1=-2.5
y2=2.5
dy=0.15

# Use -R to specify epicentral distances directly and -e to compute spatial derivatives
grt static greenfn -Mmilrow -D${depsrc}/${deprcv} -R0/10/0.15 -e -Ostgrn.nc

# Use -N for ZNE output and -X/-Y to define a 2D receiver grid
grt static syn -S1e24 -M33/50/120 -e -N -Gstgrn.nc -X$x1/$x2/$dx -Y$y1/$y2/$dy -Ostsyn_dc_zne.nc

# Compute strain
grt static strain -Gstsyn_dc_zne.nc

# Compute dilatation
grt static dilatation -Gstsyn_dc_zne.nc

# Compute rotation
grt static rotation -Gstsyn_dc_zne.nc

# Compute stress
grt static stress -Gstsyn_dc_zne.nc
# END

# BEGIN SPROJ
# Specify the receiver fault geometry independently of the focal mechanism
grt static sproj -Gstsyn_dc_zne.nc -M90/60/0
# END SPROJ

# BEGIN COULOMB
grt static coulomb -Gstsyn_dc_zne.nc -F0.4
# END COULOMB

python run.py

python plot.py

# Archive the page, input files, scripts, and results
rm -f *.tar.gz
example=$(basename "$PWD")
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" "${example}.tar.gz"

# Remove the results after archiving to save disk space
rm -f stgrn.nc stsyn_*.nc
