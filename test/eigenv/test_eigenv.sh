#!/bin/bash

set -euo pipefail
source ../common.sh

grt eigenv -h
grt disp2asc -h
grt eigenv -M../milrow -SR -F0/0.5/0.1 -N -Cphase_R.nc
grt eigenv -M../milrow -SL -F0/0.5/0.1 -N2 -T+t3 -P2 -Cphase_L.nc
grt eigenv -M../milrow -SL -F0.5 -N0 -Cphase_L_first.nc
grt eigenv -M../milrow -SL -F0.5 -N -Cphase_L_all.nc
grt eigenv -M../milrow -SR -F0.5 -T+t2+c8 -Cphase_tol.nc
grt eigenv -M../milrow -SR -F0.5 -N -T+u3 -Cphase_dc_R.nc
grt eigenv -M../milrow -SL -F0.5 -N -T+u3 -Cphase_dc_L.nc
grt eigenv -M../milrow -SR -G -F0.5 -Cphase_grt.nc
grt eigenv -M../milrow -SR -I -F0.5 -N -Cphase_iref.nc
grt eigenv -M../milrow -SL -I -T+r8 -F0.5 -N -Cphase_iref_tol.nc
grt eigenv -M../milrow -SR -G -I -F0.5 -Cphase_grt_iref.nc
grt eigenv -M../seafloor2 -SR -F0.5 -Cphase_fluid.nc
grt eigenv -M../milrow -SR -F2/4/1+p -Cphase_p.nc
grt eigenv -M../milrow -SR -G -X1+c3/5.5+i1 > secular.txt
grt eigenv -M../seafloor2 -SR -X1+c3/4.5+i3 -T+u2 > /dev/null
grt eigenv -M../milrow -SR -X1+c3/4.5 -T+u2 > secular_fixed_R.txt
grt eigenv -M../milrow -SL -X1+c3/4.5 -T+u2 > secular_fixed_L.txt
# 顶底边界组合，有限底界面位于模型末行顶面
grt eigenv -M../milrow -BfF -SR -F0.5 -V0.5/8 -N2 -Cphase_ff.nc
grt eigenv -M../milrow -BfR -SL -F0.5 -V0.5/8 -N2 -Cphase_fr.nc
grt eigenv -M../milrow -BrF -SL -F0.5 -V0.5/8 -N2 -Cphase_rf.nc
grt eigenv -M../milrow -BrR -SR -F0.5 -V0.5/8 -N2 -Cphase_rr.nc
grt eigenv -M../milrow -BrH -SL -F0.5 -N2 -Cphase_rh.nc
grt eigenv -M../milrow -BhF -SR -X0.5 -T+u1 > /dev/null
grt eigenv -M../milrow -BhR -SL -X0.5 -T+u1 > /dev/null
grt eigenv -M../milrow -BhH -SR -X0.5 -T+u1 > /dev/null
grt eigenv -M../milrow -BfR -SR -X1 -V1/8 -T+u1 > /dev/null

grt disp2asc -Cphase_R.nc -N > phase.txt
grt disp2asc -Cphase_iref.nc -N > phase.txt
grt disp2asc -Cphase_grt.nc -N > phase.txt
grt disp2asc -Cphase_fluid.nc -N > phase.txt
grt disp2asc -Cphase_R.nc -F0.2/0.5/0.1 -N0/1 > phase.txt
grt disp2asc -Cphase_p.nc -F2+p > phase.txt

# 面波类型不可设置为 R、L 之外的值
expect_fail grt eigenv -M../milrow -SX -F0.5 -Cphase_bad.nc
# 频率采样间隔不可为零或负数
expect_fail grt eigenv -M../milrow -SR -F0/1/0 -Cphase_bad.nc
# 全固体模型指定参考层时需要使用 GRT
expect_fail grt eigenv -M../milrow -SR -X1+c3/5.5+i1
# 不可同时设置相速度文件和群速度文件
expect_fail grt disp2asc -Cphase_R.nc -Uphase_L.nc

# 周期不可为零或负数
expect_fail grt eigenv -M../milrow -SR -F0+p -Cphase_bad.nc

# 两端均无半空间时必须指定相速度范围
expect_fail grt eigenv -M../milrow -BfF -SR -F0.5 -Cphase_bad.nc
# 不支持的边界条件
expect_fail grt eigenv -M../milrow -Bx -SR -F0.5 -Cphase_bad.nc
grt eigenv -M../milrow -BrH -G -SR -F0.5 -Cphase_rigid_grt.nc
grt eigenv -M../milrow -BfF -G -SL -F0.5 -V1/8 -N2 -Cphase_plate_grt.nc
grt eigenv -M../milrow -BhH -G -SR -X0.5 -V1/1.6 -T+u1 > /dev/null

# 含液体层时不可显式指定边界条件，包括默认边界条件
expect_fail grt eigenv -M../seafloor2 -BrH -SR -F0.5 -Cphase_bad.nc
expect_fail grt eigenv -M../seafloor2 -BfH -SR -F0.5 -Cphase_bad.nc
expect_fail grt eigenv -M../seafloor2 -BfH -G -SR -F0.5 -Cphase_bad.nc
grt eigenv -M../milrow -BrH -I -SR -F0.5 -Cphase_rigid_iref.nc
# 不可同时指定两处相速度范围
expect_fail grt eigenv -M../milrow -SR -X1+c1/5 -V1/5
# 相速度搜索上限必须大于下限
expect_fail grt eigenv -M../milrow -SR -F0.5 -V5/1 -Cphase_bad.nc

python -u test_eigenv.py

rm -rf phase_*.nc phase.txt secular.txt secular_fixed_*.txt
