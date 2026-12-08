#!/bin/bash

set -euo pipefail

mkdir -p results

# 多层模型底部固定为半空间，顶部依次取自由、刚性和半空间
for boundary in fH rH hH; do
    for wave in R L; do
        grt eigenv -Mmultilayer -B${boundary} -S${wave} -F0.1/4/0.025 -N3 -I -s -Cresults/multilayer_${boundary}_${wave}.nc
        if [[ "$boundary" == hH ]]; then
            grt eigenfn -Cresults/multilayer_${boundary}_${wave}.nc -F4 -N0/3 -Wresults/multilayer_fn_${boundary}_${wave}.nc+z-1.5/4.5/0.01
        else
            grt eigenfn -Cresults/multilayer_${boundary}_${wave}.nc -F4 -N0/3 -Wresults/multilayer_fn_${boundary}_${wave}.nc+z0/4.5/0.01
        fi
    done
done

# 均匀单层的末行为底界面占位，比较自由和刚性边界的四种组合
for boundary in fF fR rF rR; do
    for wave in R L; do
        grt eigenv -Msingle_layer -B${boundary} -S${wave} -F0.1/4/0.025 -V0.2/20 -N3 -I -s -Cresults/single_layer_${boundary}_${wave}.nc
        grt eigenfn -Cresults/single_layer_${boundary}_${wave}.nc -F4 -N0/3 -Wresults/single_layer_fn_${boundary}_${wave}.nc+z0/1/0.005
    done
done

python plot.py

cp multilayer_dispersion.svg cover.svg

ex=$(basename "$(pwd)")
rm -f "$ex.tar.gz"
cd .. && tar -czvf "${ex}.tar.gz" "${ex}" && mv "${ex}.tar.gz" "${ex}" && cd -

rm -rf results
