#!/bin/bash

set -euo pipefail

# Use the saved figures for documentation builds. Pass --local to regenerate them
if [[ ${1:-} == --local ]]; then
    # BEGIN GREENFN
    grt greenfn -Mgil7 -Ds2/20/2 -Dr0 -R50/200/2 -N900/0.2 -E-15 -H0/0.65+h0.2 -Gs -Ogrn -s
    # END GREENFN

    python download.py
    python preprocess.py

    # BEGIN GCAP
    grt gcap config.yaml
    # END GCAP

    python plot_result.py
    bash plot_map.sh
fi

ex=$(basename "$(pwd)")
rm -f "$ex.tar.gz"
cd .. && tar -czvf "${ex}.tar.gz" "${ex}" && mv "${ex}.tar.gz" "${ex}" && cd -
