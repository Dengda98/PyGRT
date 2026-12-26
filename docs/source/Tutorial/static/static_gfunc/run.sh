#!/bin/bash
set -euo pipefail

# BEGIN GRN
grt static greenfn -Mmilrow -D2/0 -R0/10/0.1 -Ostgrn.nc
# END GRN

ncdump -h stgrn.nc > grn_head

python run.py

# Archive the page, input files, scripts, and results
rm -f *.tar.gz
example=$(basename "$PWD")
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" "${example}.tar.gz"

# Remove the results after archiving to save disk space
rm -f stgrn.nc
