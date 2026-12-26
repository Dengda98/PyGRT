#!/bin/bash

set -euo pipefail

# BEGIN KERNEL
grt greenfn -Mmilrow -D2/0 -R10,100 -N500/0.02 -H0.5/0.5 -A1e-3 -S -OGRN
# END KERNEL

python run.py

# Archive the page, input files, scripts, and results
example=$(basename "$PWD")
rm -f "${example}.tar.gz"
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" .
