#!/bin/bash

set -euo pipefail

# Use a surface receiver at 200 km without subdividing the subfaults further
# -e also outputs all nine spatial derivatives of displacement
grt syn -GGRN -Cfault.inr+i0/0 -R200 -A10 -Dr0 -I1 -N -e -Osyn

# Normal stress is positive in tension and shear stress is positive in the rake direction
grt stress  -Gsyn
grt sproj   -Gsyn -M90/32/90
grt coulomb -Gsyn -F0.4
