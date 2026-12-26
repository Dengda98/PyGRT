#!/bin/bash 

set -euo pipefail

rm -rf KERNEL *.svg

# -----------------------------------------------------------------
# BEGIN KERNEL
# +w controls the imaginary frequency and thus the width of the bright bands in the spectrum
grt kernel -Mmod1 -D0.03/0 -F0/25/0.1+w2 -C0.1/0.6/5e-3 -OKERNEL
# END KERNEL
# -----------------------------------------------------------------

python run.py

# Archive the page, input files, scripts, and results
example=$(basename "$PWD")
rm -f "${example}.tar.gz"
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" .

rm -rf KERNEL
