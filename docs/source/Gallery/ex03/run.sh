#!/bin/bash 

set -euo pipefail

rm -rf GRN* milrow_sdep* *.tar.gz

# Use the existing figures by default. Pass --local to recompute the results and redraw the figures
if [[ ${1:-} == --local ]]; then
    bash run_milrow_grt.sh_
    bash run_milrow_cps.sh_
    python plot_cps_grt.py
    python plot_cps_pygrt.py
fi

cp compare_cps_grt.svg cover.svg

ex=$(basename $(pwd))
cd .. && tar -czvf ${ex}.tar.gz ${ex} && mv ${ex}.tar.gz ${ex} && cd -

rm -rf GRN* milrow_sdep*
