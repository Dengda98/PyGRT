#!/bin/bash

set -euo pipefail
source ../common.sh
create_test_files

grt modsum -h
grt eigenv -M../milrow -SR -F0/0.5/0.1 -N -Cphase_R.nc
grt eigenv -M../milrow -SL -I -F0/0.5/0.1 -N -Cphase_L.nc
grt modsum -Cphase_R.nc -D2/1 -R100 -N0 -W2 -e -OGRN
grt modsum -Cphase_L.nc -D2/1 -R100 -N -W2 -F+h0 -e -OGRN
grt modsum -Cphase_R.nc -Ds1,2 -Dr0,1 -R100,120 -N0 -F0.1/0.4+l0.1 -E-2/9 -P2 -OGRN
grt modsum -Cphase_R.nc -D2/1 -R100 -N0 -Ep-1 -Gev -OGRN
grt modsum -Cphase_R.nc -D2/1 -Rdists -N0 -OGRN

grt eigenv -M../milrow -SR -BrH -G -F0/0.5/0.1 -Cphase_R.nc
grt modsum -Cphase_R.nc -D2/1 -R100 -OGRN
grt eigenv -M../milrow -SL -BfR -V1/8 -F0/0.5/0.1 -N2 -Cphase_L.nc
grt modsum -Cphase_L.nc -D2/1 -R100 -N -OGRN

# 含水层模型的 Rayleigh 波模态叠加
grt eigenv -M../seafloor2 -SR -BrH -F0/0.5/0.1 -Cphase_water.nc
grt modsum -Cphase_water.nc -D0.25/0.3 -R100 -Ge -OGRN_water

# 水层分隔模型的 Love 波模态叠加
grt eigenv -M../fluid_guides -SL -F0/1/0.2 -N -Cphase_guides.nc
grt modsum -Cphase_guides.nc -D0.4/1.4 -R100 -N -Gh -OGRN_guides

# 未指定多深度参数对应的接收深度
expect_fail grt modsum -Cphase_R.nc -Ds1,2 -R100 -N0 -OGRN
# 震中距列表不可包含逆序或重复值
expect_fail grt modsum -Cphase_R.nc -D2/1 -R100,50 -N0 -OGRN

# 升采样倍数不可为零或负数
expect_fail grt modsum -Cphase_R.nc -D2/1 -R100 -N0 -W0 -OGRN

python -u test_modsum.py

rm -rf GRN GRN_water GRN_guides phase_R.nc phase_L.nc phase_water.nc phase_guides.nc
remove_test_files
