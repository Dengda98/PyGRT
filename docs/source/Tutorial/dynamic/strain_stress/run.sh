#!/bin/bash
set -euo pipefail

# --------------------------------------------------------------------------------------
# BEGIN GRN
# Use -e to compute spatial derivatives
grt greenfn -Mmilrow -D2/0 -N1500/0.02 -OGRN -R30 -e
# END GRN
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
# BEGIN SYN DC
# -e: spatial derivatives, -I1: step response, -D: asymmetric cosine pulse (0.5 s rise, 1.5 s fall)
grt syn -GGRN/milrow_2_0_30 -S1e24 -A30 -M33/50/120 -Osyn_dc -e -I1 -Dc/0.5/1.5
# END SYN DC
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
# BEGIN ZNE
# Use -N for ZNE output
grt syn -GGRN/milrow_2_0_30 -S1e24 -A30 -M33/50/120 -Osyn_dc_zne -e -N -I1 -Dc/0.5/1.5
# END ZNE
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
# BEGIN STRAIN 
# Write the strain tensor as SAC files in the specified input directory
grt strain -Gsyn_dc_zne
# END STRAIN
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
# BEGIN DILATATION
grt dilatation -Gsyn_dc_zne
# END DILATATION
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
# BEGIN ROTATION 
# Write the rotation tensor as SAC files in the specified input directory
grt rotation -Gsyn_dc_zne
# END ROTATION
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
# BEGIN STRESS 
# Write the stress tensor as SAC files in the specified input directory
grt stress -Gsyn_dc_zne
# END STRESS
# --------------------------------------------------------------------------------------

# BEGIN SPROJ
# Specify the receiver fault geometry independently of the focal mechanism
grt sproj -Gsyn_dc_zne -M90/60/0
# END SPROJ

# BEGIN COULOMB
grt coulomb -Gsyn_dc_zne -F0.4
# END COULOMB

python run.py

python plot.py

# Archive the page, input files, scripts, and results
rm -f *.tar.gz
example=$(basename "$PWD")
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" "${example}.tar.gz"

# Remove the results after archiving to save disk space
rm -rf GRN syn_dc syn_dc_zne
