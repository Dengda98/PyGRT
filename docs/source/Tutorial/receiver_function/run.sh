#!/bin/bash

set -euo pipefail

# -----------------------------------------------------------------------------------
# BEGIN CLI RCVFN
# Use horizontal ray parameter for P waves and incidence angle in the lower half-space for SV waves
grt rcvfn -Mmod1 -P0.03 -TP -N500/0.1 -A5.0 -E-10 -W -OCLI_P
grt rcvfn -Mmod1 -I10/0 -TS -N500/0.1 -A5.0 -E-10 -W -OCLI_S
# END CLI RCVFN
# -----------------------------------------------------------------------------------

python run.py

python plot.py

# Archive the page, input files, scripts, and results
rm -f *.tar.gz
example=$(basename "$PWD")
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" "${example}.tar.gz"

# Remove the results after archiving to save disk space
rm -rf CLI_* PY_*
