#!/bin/bash

set -euo pipefail

# Build a static Green's function library using the six-layer model from the USGS FSP file
grt static greenfn -Musgs.model -Ds1/35/2 -Dr0 -R0/500/2.0 -Ostgrn.nc -e

