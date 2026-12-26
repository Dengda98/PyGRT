#!/bin/bash

set -euo pipefail

python 01_create_input_files.py

# Use the saved figures for documentation builds because this example is computationally expensive
# To recompute the results, run bash reproduce.sh in this directory

cp ambient_figures/profiles/STA001.png cover.png

ex=$(basename "$(pwd)")
rm -f "$ex.tar.gz"
cd .. && tar -czvf "${ex}.tar.gz" "${ex}" && mv "${ex}.tar.gz" "${ex}" && cd -
