#!/bin/bash
set -euo pipefail

rm -f syn_mt_intdif_*.svg syn_sf_trig.svg syn_sf_cosine.svg

# BEGIN GRN
# For each source depth, receiver depth, and epicentral distance,
# save Green's functions as SAC files in GRN/milrow_{depsrc}_{deprcv}_{dist}/
grt greenfn -Mmilrow -D2/0 -N500/0.02 -OGRN -R5,8,10
# END GRN

# BEGIN SYN SOURCES
# The synthetic seismograms are saved as SAC files in the corresponding output directories

# Explosion source with a scalar moment of 1e24 dyne cm
grt syn -GGRN/milrow_2_0_10 -S1e24 -A30 -I1 -Osyn_ex
# Point -G to the library root for linear interpolation by default or use -i0 for nearest neighbors
# Omit -Ds/-Dr because each depth has only one value. -R7 interpolates between the 5 km and 8 km nodes
# grt syn -GGRN -R7 -S1e24 -A30 -I1 -Osyn_ex

# Single force: (fN, fE, fZ) = (1, -0.5, 2) along north, east, and down, scaled by 1e16 dyne
grt syn -GGRN/milrow_2_0_10 -S1e16 -A30 -F1/-0.5/2 -Osyn_sf

# Shear source: strike/dip/rake = 33/50/120 degrees, scalar moment = 1e24 dyne cm
grt syn -GGRN/milrow_2_0_10 -S1e24 -A30 -M33/50/120 -I1 -Osyn_dc

# Strike-slip source: strike/dip/rake = 33/90/0 degrees, scalar moment = 1e24 dyne cm
grt syn -GGRN/milrow_2_0_10 -S1e24 -A30 -M33/90/0 -I1 -Osyn_dc2

# Tensile source: strike/dip = 33/50 degrees, scalar moment = 1e24 dyne cm
grt syn -GGRN/milrow_2_0_10 -S1e24 -A30 -M33/50 -I1 -Osyn_ts

# Moment tensor: scalar moment = 1e24 dyne cm. The -T indices X, Y, Z denote north, east, down
grt syn -GGRN/milrow_2_0_10 -S1e24 -A30 -T0.1/-0.2/1.0/0.3/-0.5/-2.0 -I1 -Osyn_mt
# END SYN SOURCES

# BEGIN ZNE
# Use -N for ZNE output
grt syn -GGRN/milrow_2_0_10 -S1e24 -A30 -M33/50/120 -I1 -Osyn_dc_zne -N
# END ZNE

# BEGIN TIME FUNC
# For the shear source above, -I1 models a step-like change in slip
# -Dt sets the trapezoidal pulse durations: rise/plateau/fall
# A zero plateau duration gives a triangular pulse
grt syn -GGRN/milrow_2_0_10 -S1e24 -A30 -M33/50/120 -I1 -Osyn_dc_trig -Dt/0.3/0/0.3
# -Dc sets the rise time/fall time of an asymmetric cosine pulse
grt syn -GGRN/milrow_2_0_10 -S1e24 -A30 -M33/50/120 -I1 -Osyn_dc_cosine -Dc/0.1/0.5
# END TIME FUNC

python run.py
python plot.py

# Archive the page, input files, scripts, and results
rm -f *.tar.gz
example=$(basename "$PWD")
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" "${example}.tar.gz"

# Remove the results after archiving to save disk space
rm -rf GRN syn_ex syn_sf syn_dc syn_dc2 syn_ts syn_mt syn_dc_zne syn_dc_trig syn_dc_cosine
