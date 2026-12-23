#!/bin/bash

set -euo pipefail

rm -rf GRN* *.svg *.tar.gz

grt greenfn -Mmilrow -OGRN -N1400/1 -D2/0 -R1800 -E100

python plot.py

cp far_field.svg cover.svg

ex=$(basename $(pwd))
cd .. && tar -czvf ${ex}.tar.gz ${ex} && mv ${ex}.tar.gz ${ex} && cd -

rm -rf GRN*
