#!/bin/bash
set -euo pipefail

# Prepare the finite-source input
cat > fault.inp << 'EOF'
  #  X-start  Y-start    X-fin    Y-fin Kode   rt.lat  reverse      dip      top      bot
--- -------- -------- -------- -------- ---- -------- -------- -------- -------- --------
  1   -4.000    0.000    4.000    0.000  100    2.000    0.000   60.000    2.000    5.464
EOF

# Generate subfaults, time functions, and delays for rupture spreading from the center of the fault plane
grt faultdiv -Ffault.inp -I1/1 -R2.5+o4/2 -Dc/1/1 -Ofault_rupture.inp

# BEGIN GRN
grt greenfn -Mmod3 -Ds2/6/1 -Dr0 -R2/36/2 -N512/0.1 -OGRN -e
# END GRN

# BEGIN SRC SYN
# Each row describes a 1 x 1 km subfault. Use +i0/0 to place one source at its center
# Omit the global -D option to preserve the rupture delays in the file
grt syn -GGRN -Cfault_rupture.inp+i0/0 -R20 -A30 -Dr0 -Osyn_ff -e -I1
grt stress -Gsyn_ff
grt sproj -Gsyn_ff -M90/60/0
grt coulomb -Gsyn_ff -F0.4
# END SRC SYN

python run.py
python plot.py

# Archive the page, input files, scripts, and results
rm -f *.tar.gz
example=$(basename "$PWD")
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" "${example}.tar.gz"

# Remove the results after archiving to save disk space
rm -rf GRN syn_ff
