#!/bin/bash
set -euo pipefail

# Prepare the finite-source input
cat > fault.inp << 'EOF'
  #  X-start  Y-start    X-fin    Y-fin Kode   rt.lat  reverse      dip      top      bot
--- -------- -------- -------- -------- ---- -------- -------- -------- -------- --------
  1   -4.000    0.000    4.000    0.000  100    2.000    0.000   60.000    2.000    5.464
EOF

# BEGIN GRN
# Place receivers at the surface and use -e to include spatial derivatives of displacement
grt static greenfn -Mmod3 -Ds2/6/1 -Dr0 -R0/36/2 -Ostgrn.nc -e
# END GRN

# BEGIN SRC SYN
# Use a finite source and output ZNE displacements and their derivatives on a 2D surface grid
grt static syn -Gstgrn.nc -Cfault.inp+i1/1 -Dr0 -N -X-20/20/1 -Y-20/20/1 -Ostsyn_ff.nc -e
# END SRC SYN

# BEGIN COULOMB
grt static stress -Gstsyn_ff.nc
grt static sproj -Gstsyn_ff.nc -M90/60/0
grt static coulomb -Gstsyn_ff.nc -F0.4
# END COULOMB

# Plot the results
python run.py
python plot.py

# Archive the page, input files, scripts, and results
rm -f *.tar.gz
example=$(basename "$PWD")
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" "${example}.tar.gz"

# Remove the results after archiving to save disk space
rm -f stgrn.nc stsyn_ff.nc
