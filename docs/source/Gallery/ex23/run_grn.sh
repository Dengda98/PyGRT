#!/bin/bash

set -euo pipefail

# Use the six-layer USGS FSP model and a surface receiver. Compute only shear-source Green's functions and their spatial derivatives
rm -rf GRN
grt greenfn -Musgs.model -Ds2/35/3 -Dr0 -R180/300/10 -N500/1.0+n10 -Gs -e -OGRN
