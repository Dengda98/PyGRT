#!/bin/bash

set -euo pipefail

# Add Qp and Qs to each layer of the elastic model
awk '!/^#/ {print $0, 100, 50}' model > model_Q

# Convolve the shear impulse response with a triangular moment-rate pulse to obtain velocity
for model in model model_Q; do
    grt greenfn -M$model -N400/0.05+n5 -D7/0 -R20 -Gs -OGRN_$model
    grt syn -GGRN_$model -A60 -S1e24 -M33/50/120 -Dt/0.5/0/0.5 -Osyn_$model
done

python plot.py

cp compare.svg cover.svg

ex=$(basename "$(pwd)")
rm -f "$ex.tar.gz"
cd .. && tar -czvf "$ex.tar.gz" "$ex" && mv "$ex.tar.gz" "$ex" && cd -

rm -rf model_Q GRN_model GRN_model_Q syn_model syn_model_Q
