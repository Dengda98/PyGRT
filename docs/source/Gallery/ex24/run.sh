#!/bin/bash

set -euo pipefail

# The 2 x 2 library contains only the corners. Compute Green's functions separately at the exact target
grt greenfn -Mmilrow -Ds4.5,5.5 -Dr0 -R9,11 -N1000/0.02 -OGRN -s
grt greenfn -Mmilrow -D5/0 -R10 -N1000/0.02 -OGRN_EXACT -s

# Convolve the shear response with a trapezoidal pulse and integrate once for the step response in ZRT
SET="-A30 -S1e23 -M33/50/120 -Dt/0.2/0.2/0.2 -I1"
grt syn -GGRN -Ds5 -Dr0 -R10 $SET -Osyn_p_aligned
grt syn -GGRN -Ds5 -Dr0 -R10 $SET -i0 -Osyn_nearest
grt syn -GGRN_EXACT/milrow_5_0_10 $SET -Osyn_exact

# Use the same focal mechanism and time processing at all four corners for linear interpolation
mkdir -p syn_linear
for depth in 4.5 5.5; do
    for distance in 9 11; do
        grt syn -GGRN/milrow_${depth}_0_${distance} $SET -Osyn_linear/${depth}_${distance}
    done
done

python plot.py

cp comparison.svg cover.svg

ex=$(basename "$(pwd)")
rm -f "$ex.tar.gz"
cd .. && tar -czvf "${ex}.tar.gz" "${ex}" && mv "${ex}.tar.gz" "${ex}" && cd -

rm -rf GRN GRN_EXACT syn_p_aligned syn_nearest syn_exact syn_linear
