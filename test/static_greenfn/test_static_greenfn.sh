#!/bin/bash

set -euo pipefail
source ../common.sh
create_test_files

grt static greenfn -h

# 默认计算、单层半空间和位移空间导数
grt static greenfn -M../milrow -D2/0 -R0/4/2 -Ostgrn.nc
grt static greenfn -M../halfspace -D1/0 -R0,3 -e -Ostgrn.nc
grt static greenfn -M../milrow -D2/0 -R100,120 -BrH -Ostgrn.nc

# 自适应采样、积分上限和等深时的核函数输出
grt static greenfn -M../milrow -D2/2 -R3 -A1e-3 -K+k40 -S -Ostgrn.nc
grt ker2asc stgrtstats/milrow_2_2/K > kernel.txt

# 接收网格和多深度格林函数库
grt static greenfn -M../milrow -D2/0 -X-2/2/2 -Y-2/2/2 -Ostgrn.nc
grt static greenfn -M../milrow -Ds1,2 -Dr0/1/1 -Rdists -Ostgrn.nc
grt static greenfn -M../milrow -Dsdepsrc -Drdeprcv -R0/4/2 -e -Ostgrn.nc

# 自适应采样容差必须为正数
expect_fail grt static greenfn -M../milrow -D2/0 -R3 -A0 -Ostgrn.nc
# 静态解不支持双自由边界
expect_fail grt static greenfn -M../milrow -D2/0 -R3 -BfF -Ostgrn.nc
# 未指定多深度参数对应的接收深度
expect_fail grt static greenfn -M../milrow -Ds1,2 -R0/4/2 -Ostgrn.nc
# 接收网格不可只设置北向坐标
expect_fail grt static greenfn -M../milrow -D2/0 -X-2/2/2 -Ostgrn.nc

python -u test_static_greenfn.py

rm -rf stgrn.nc stgrtstats kernel.txt
remove_test_files
