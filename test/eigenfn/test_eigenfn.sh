#!/bin/bash

set -euo pipefail
source ../common.sh

grt eigenfn -h
grt eigenv -M../milrow -SR -F0/0.5/0.1 -N -Cphase.nc
grt eigenfn -Cphase.nc -F0.5 -N0/2 -Wegn.nc+z0/10/1 -Ugroup.nc -K+ccsens.nc+uusens.nc+z1+xenergy.nc
grt eigenfn -Cphase.nc -F2+p -N0 -Wegn.nc+z1
grt eigenfn -Cphase.nc -F0.2/0.5 -N -Ugroup.nc
grt disp2asc -Ugroup.nc -N > group.txt
grt eigenfn -Cphase.nc -F0.2/0.5 -N0/2 -K+uusens.nc+s0.001+z1
grt eigenv -M../milrow -SR -I -F0/0.5/0.1 -N -Cphase.nc
grt eigenfn -Cphase.nc -F0.5 -N0/2 -Wegn.nc -Ugroup.nc

# 单独导出 Love 波能量积分
grt eigenv -M../milrow -SL -F0.5 -N -Cphase.nc
grt eigenfn -Cphase.nc -N -K+xenergy.nc

grt eigenv -M../milrow -SR -BfF -V0.5/8 -F0.5 -N2 -Cphase.nc
grt eigenfn -Cphase.nc -N -Wegn.nc+z0/36/1 -Ugroup.nc -K+ccsens.nc+uusens.nc+s0.001+z1
grt eigenv -M../milrow -SL -BrR -G -V1/8 -F0.5 -N2 -I -Cphase.nc
grt eigenfn -Cphase.nc -N -Wegn.nc -Ugroup.nc -K+xenergy.nc

# 水层分隔模型的 Love 波本征函数
grt eigenv -M../fluid_guides -SL -F1 -N -Cphase.nc
grt eigenfn -Cphase.nc -N -Wegn.nc+z0/3/0.5

# 从含液层的频散文件恢复上半空间和参考层
grt eigenv -M../seafloor2 -SR -BhH -F1 -I -Cphase.nc
grt eigenfn -Cphase.nc -Wegn.nc+z-0.5/1/0.5

# 深度采样间隔不可为零或负数
expect_fail grt eigenfn -Cphase.nc -Wegn.nc+z0/10/0
# 输入的频散文件不存在
expect_fail grt eigenfn -Cmissing.nc -Ugroup.nc
# 频率采样间隔不可为零或负数
expect_fail grt disp2asc -Ugroup.nc -F0.1/0.5/0

# 模态阶数不可为负数
expect_fail grt eigenfn -Cphase.nc -N-1 -Ugroup.nc

python -u test_eigenfn.py

rm -rf phase.nc egn.nc group.nc csens.nc usens.nc energy.nc group.txt
