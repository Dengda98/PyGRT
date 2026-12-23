#!/bin/bash

set -euo pipefail

# BEGIN KERNEL
grt greenfn -Mmilrow -D2/0 -R10,100 -N500/0.02 -H0.5/0.5 -A1e-3 -S -OGRN
# END KERNEL

python run.py
