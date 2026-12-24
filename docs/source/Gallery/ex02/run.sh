#!/bin/bash

set -euo pipefail

rm -rf compare_z.svg compare_r.svg cover.svg ex02.tar.gz GRN

depsrc=2
deprcv=3.2
dist=10
diff=0.001
deprcv2=$(awk -v z="$deprcv" -v d="$diff" 'BEGIN {printf "%.3f", z+d}')
dist2=$(awk -v r="$dist" -v d="$diff" 'BEGIN {printf "%.3f", r+d}')

greenfn=(grt greenfn -Mmodel -OGRN -N200/0.08+n8 -H+h0.3)
"${greenfn[@]}" -D$depsrc/$deprcv  -R$dist -e
"${greenfn[@]}" -D$depsrc/$deprcv2 -R$dist
"${greenfn[@]}" -D$depsrc/$deprcv  -R$dist2

python plot.py
cp compare_z.svg cover.svg

ex=$(basename "$(pwd)")
cd .. && tar -czvf "$ex.tar.gz" "$ex" && mv "$ex.tar.gz" "$ex" && cd -

rm -rf GRN
