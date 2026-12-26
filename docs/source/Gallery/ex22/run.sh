#!/bin/bash

set -euo pipefail

python plot_geometry.py

mkdir -p inputs results

# BEGIN FAULTDIV
# Mesh both faults at six scales. Set slip rates and rupture delays at subfault centers
for dx in 10 5 2.5 2 1 0.5; do
    grt faultdiv -Fstrike_slip.inr -I${dx}/${dx} -R3.5+d0  -Dt/0/0.5/0 -Oinputs/strike_slip_dx${dx}.inp
    grt faultdiv -Fthrust.inr      -I${dx}/${dx} -R3.5+d90 -Dt/0/0.5/0 -Oinputs/thrust_dx${dx}.inp
done
# END FAULTDIV

python plot_faultdiv.py
bash plot_delay.sh

# BEGIN LAMB
# +i0/0 keeps the faultdiv mesh and uses the time function and rupture delay at the end of each row
# -I1 integrates the rectangular slip-rate response to give displacement for a linear slip ramp
for dx in 10 5 2.5 2 1 0.5; do
    grt lamb -H8/4.62/3.3 -N200/0.06 -Cinputs/strike_slip_dx${dx}.inp+i0/0 -R20 -A0 -Dr2 -I1 -Oresults/strike_slip_dx${dx}_z2
    grt lamb -H8/4.62/3.3 -N200/0.06 -Cinputs/thrust_dx${dx}.inp+i0/0      -R20 -A0 -Dr2 -I1 -Oresults/thrust_dx${dx}_z2
done

# Use the surface receiver on the finest mesh for the gray reference curves
grt lamb -H8/4.62/3.3 -N200/0.06 -Cinputs/strike_slip_dx0.5.inp+i0/0 -R20 -A0 -Dr0 -I1 -Oresults/strike_slip_dx0.5_z0
grt lamb -H8/4.62/3.3 -N200/0.06 -Cinputs/thrust_dx0.5.inp+i0/0      -R20 -A0 -Dr0 -I1 -Oresults/thrust_dx0.5_z0
# END LAMB

python plot.py

cp fig_5_8_3.svg cover.svg


ex=$(basename "$(pwd)")
rm -f "$ex.tar.gz"
cd .. && tar -czvf "$ex.tar.gz" "$ex" && mv "$ex.tar.gz" "$ex" && cd -

# Remove the inputs and results after archiving them
rm -rf inputs results
