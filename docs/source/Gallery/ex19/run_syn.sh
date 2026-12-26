#!/bin/bash

set -euo pipefail

XY="-X-200/200/10 -Y-210/210/10"

# Latitude and longitude of the reference point
lat0="-8.3101000"
lon0="121.3517000"

# Solution for the layered model
OUT="stsyn_ff.nc"
grt static syn -Gstgrn.nc -Ccoulomb-fault.inp -Dr0 $XY -e -N -O$OUT

grt static stress -G$OUT
grt static sproj -G$OUT -M90/32/90
grt static coulomb -G$OUT -F0.4
grt xy2geo -G$OUT -R$lat0/$lon0 -O${OUT}.geo

# Use Okada's analytical solution for comparison
OUT="okada_ff.nc"
grt okada -H6/3.464/2.7 -Ccoulomb-fault.inp -Dr0 $XY -e -N -O$OUT

grt static stress -G$OUT
grt static sproj -G$OUT -M90/32/90
grt static coulomb -G$OUT -F0.4
grt xy2geo -G$OUT -R$lat0/$lon0 -O${OUT}.geo

