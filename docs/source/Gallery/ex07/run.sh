#!/bin/bash 

set -euo pipefail

rm -rf GRN GRN_Rayleigh phase_R.nc *.svg *.tar.gz

# 震中距数组
# 输出到文件
seq -f "%.2f" 0.5 0.01 1.5 > dists

# 震源台站都在地表
depsrc=0
deprcv=0

# 时窗
nt=800
dt=0.02  # 50Hz

modname="mod"
out="GRN"

# 计算垂直力源的全波格林函数
grt greenfn -M${modname} -O${out} -N${nt}/${dt} -D${depsrc}/${deprcv} -Rdists -Gv

# 使用与全波解一致的频率间隔 1/(nt*dt) 和最高频率 1/(2*dt)，叠加各阶 Rayleigh 波
grt eigenv -M${modname} -SR -F0/25/0.0625 -N -Cphase_R.nc
grt modsum -Cphase_R.nc -OGRN_Rayleigh -D${depsrc}/${deprcv} -Rdists -Gv -N

python plot.py

cp multi_traces.svg cover.svg

ex=$(basename $(pwd))
cd .. && tar -czvf ${ex}.tar.gz ${ex} && mv ${ex}.tar.gz ${ex} && cd -

rm -rf GRN GRN_Rayleigh phase_R.nc dists
