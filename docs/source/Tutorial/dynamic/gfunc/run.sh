#!/bin/bash
set -euo pipefail

# BEGIN GRN
# For each source depth, receiver depth, and epicentral distance,
# save Green's functions as SAC files in GRN/milrow_{depsrc}_{deprcv}_{dist}/
grt greenfn -Mmilrow -D2/0 -N500/0.02 -OGRN -R5,8,10
# END GRN

# BEGIN grt.travt
grt travt -Mmilrow -D2/0 -R5,8,10
# END grt.travt

# BEGIN grt.sac2asc
grt sac2asc GRN/milrow_2_0_10/HFZ.sac > HFZ
# END grt.sac2asc

grt travt -Mmilrow -D2/0 -R5,8,10 > travt
head -n 10 HFZ > HFZ_head
echo "..." >> HFZ_head

python run.py

# Archive the page, input files, scripts, and results
rm -f *.tar.gz
example=$(basename "$PWD")
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" "${example}.tar.gz"

# Remove the results after archiving to save disk space
rm -rf GRN HFZ
