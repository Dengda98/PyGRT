#!/bin/bash

set -euo pipefail
source ../common.sh
create_test_files

grt greenfn -h

# 默认计算、时间采样、频带和时间偏移
grt greenfn -M../milrow -D2/0 -N32/0.1 -R5 -OGRN
grt greenfn -M../milrow -D2/0 -N32/0.1+w0.6+n2+f -R0,5 -e -P2 -OGRN
grt greenfn -M../milrow -D2/0 -N32/0.1+n3 -R5 -H5/5 -OGRN
grt greenfn -M../milrow -D2/0 -N33/0.1+n2 -R5 -H+h0 -OGRN
grt greenfn -M../milrow -D2/0 -N32/0.1 -R5 -H0.5/2+l0.1+h0.3 -Ep-1 -OGRN
grt greenfn -M../milrow -D2/0 -N16/1 -R100 -E-2/9 -OGRN

# 自适应采样、积分上限和等深时的核函数输出
grt greenfn -M../milrow -D2/0 -N16/0.5 -R5 -A5e-4 -K+k40+s1.5+v1.5 -OGRN
grt greenfn -M../milrow -D2/2 -N8/0.5 -R3 -Gev -S1,2 -OGRN
grt ker2asc GRN_grtstats/milrow_2_2/K_0001_* > kernel.txt

# 薄层、海水层和不同边界条件
grt greenfn -M../thin1 -D0.015/0 -N8/1 -R1 -e -OGRN_thin
grt greenfn -M../seafloor -D5/1.1 -N8/1 -R20,30 -e -OGRN_seafloor
grt greenfn -M../fluid_guides -D1/2.5 -N8/1 -R10 -OGRN_fluid
grt greenfn -M../milrow -D2/0 -N8/1 -R20 -BfF -OGRN

# 深度和震中距的列表、范围及文件输入
grt greenfn -M../milrow -Ds1/2/1 -Dr0,1 -N8/0.5 -R2/10/4 -OGRN
grt greenfn -M../milrow -Dsdepsrc -Drdeprcv -N8/0.5 -Rdists -OGRN -s

# 自适应采样容差必须为正数
expect_fail grt greenfn -M../milrow -D2/0 -N8/0.5 -R5 -A0 -OGRN
# 频带下限不可超过上限
expect_fail grt greenfn -M../milrow -D2/0 -N32/0.1 -R5 -H2/0.5 -OGRN
# 时间采样间隔必须为正数
expect_fail grt greenfn -M../milrow -D2/0 -N8/0 -R5 -OGRN
# 不可同时设置单深度和多深度参数
expect_fail grt greenfn -M../milrow -D2/0 -Ds1,2 -Dr0 -N8/0.5 -R5 -OGRN
# 震源不可位于液固界面上
expect_fail grt greenfn -M../seafloor -D1/0.3 -N8/0.5 -R3 -OGRN_seafloor

python -u test_greenfn.py

rm -rf GRN GRN_grtstats GRN_thin GRN_seafloor GRN_fluid kernel.txt
remove_test_files
