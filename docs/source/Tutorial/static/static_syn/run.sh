#!/bin/bash
set -euo pipefail

python prepare_points.py
head -n 10 rcv_pts.txt > rcv_head
echo "..." >> rcv_head

# BEGIN GRN
grt static greenfn -Mmilrow -D2/0 -R0/10/0.1 -Ostgrn.nc
# END GRN

# BEGIN SYN GRID
# Explosion source
grt static syn -Gstgrn.nc -S1e24 -X-3/3/0.15 -Y-2.5/2.5/0.15 -Ostsyn_ex.nc -N

# Single-force source
grt static syn -Gstgrn.nc -S1e16 -F1/-0.5/2 -X-3/3/0.15 -Y-2.5/2.5/0.15 -Ostsyn_sf.nc -N

# Shear source
grt static syn -Gstgrn.nc -S1e24 -M33/50/120 -X-3/3/0.15 -Y-2.5/2.5/0.15 -Ostsyn_dc.nc -N

# Shear source
grt static syn -Gstgrn.nc -S1e24 -M33/90/0 -X-3/3/0.15 -Y-2.5/2.5/0.15 -Ostsyn_dc2.nc -N

# Tensile source
grt static syn -Gstgrn.nc -S1e24 -M33/50 -X-3/3/0.15 -Y-2.5/2.5/0.15 -Ostsyn_ts.nc -N

# Tensile source
grt static syn -Gstgrn.nc -S1e24 -M33/90 -X-3/3/0.15 -Y-2.5/2.5/0.15 -Ostsyn_ts2.nc -N

# Moment tensor source
grt static syn -Gstgrn.nc -S1e24 -T0.1/-0.2/1.0/0.3/-0.5/-2.0 -X-3/3/0.15 -Y-2.5/2.5/0.15 -Ostsyn_mt.nc -N

# Moment tensor source
grt static syn -Gstgrn.nc -S1e24 -T0/-0.2/0/0/0/0 -X-3/3/0.15 -Y-2.5/2.5/0.15 -Ostsyn_mt2.nc -N
# END SYN GRID

# BEGIN SYN POINTS
# Use -Q to specify a file of arbitrary receiver coordinates
grt static syn -Gstgrn.nc -S1e24 -M33/90/0 -Qrcv_pts.txt -Ostsyn_points.nc -N
# END SYN POINTS

python run.py
bash plot.sh
python plot.py

# Archive the page, input files, scripts, and results
rm -f *.tar.gz
example=$(basename "$PWD")
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" "${example}.tar.gz"

# Remove the results after archiving to save disk space
rm -f stgrn.nc stsyn_*.nc rcv_pts.txt syn_grid.pdf
