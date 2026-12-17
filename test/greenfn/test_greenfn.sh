#!/bin/bash

set -euo pipefail
source ../common.sh
create_test_files

grt greenfn -h

# 采样、频带、积分控制和时间偏移
grt greenfn -M../milrow -D2/0 -N32/0.1 -R5 -OGRN
grt greenfn -M../milrow -D2/0 -N32/0.1+w0.6+n2+f -R5 -e -P2 -OGRN
grt greenfn -M../milrow -D2/0 -N32/0.1 -R5 -H0.5/2+l0.1+h0.3 -L10 -OGRN
grt greenfn -M../milrow -D2/0 -N32/0.1 -R5 -K+k4+f+s1.2+v1.5 -OGRN
grt greenfn -M../milrow -D2/0 -N32/1 -R100 -L+l10+o2 -E-2/9 -OGRN
grt greenfn -M../milrow -D2/0 -N32/1 -R100 -L+a1e-3 -Ep-1 -OGRN
grt greenfn -M../milrow -D2/0 -N16/1 -R10 -L20+l8+o0 -Cd -e -OGRN
grt greenfn -M../thin1 -D0.015/0 -N16/1 -R1 -Cd -L+l10 -e -OGRN_thin1
grt greenfn -M../seafloor -D5/1.1 -N16/1 -R20,30 -Cd -L+a1e-3+o30 -e -OGRN_seafloor
grt greenfn -M../seafloor2 -D1.2/0.3 -N16/1 -R10 -L+a1e-2 -e -OGRN_seafloor2
grt greenfn -M../fluid_guides -D1/2.5 -N16/1 -R10 -OGRN_fluid

# 收敛方法、边界条件、源类型和积分统计
grt greenfn -M../milrow -D0.1/0.15 -N8/0.5 -R3 -Cs1 -OGRN
grt greenfn -M../milrow -D0.1/0.1 -N8/0.5 -R3 -Cs1,d -e -OGRN
grt greenfn -M../milrow -D2/0 -N32/0.1 -R5 -Cd -BrF -OGRN
grt greenfn -M../milrow -D2/0 -N32/0.1 -R5 -Cp -BhR -OGRN
grt greenfn -M../milrow -D2/0 -N32/0.1 -R5 -Cn -BrH -Gev -S1,2 -OGRN

# 距离和深度的列表、范围、文件输入
grt greenfn -M../milrow -D2/0 -N16/0.1 -R2,5,10 -OGRN
grt greenfn -M../milrow -Ds1/2/1 -Dr0,1 -N16/0.1 -R2/10/4 -OGRN
grt greenfn -M../milrow -Dsdepsrc -Drdeprcv -N16/0.1 -Rdists -OGRN -s

# 震源不可位于液固界面上
expect_fail grt greenfn -M../seafloor -D1/0.3 -N8/0.5 -R3 -OGRN_seafloor
# 不可同时选择 DCM 和 PTAM
expect_fail grt greenfn -M../milrow -D2/0 -N8/0.5 -R3 -Cd,p -OGRN
# 组合方法间必须有逗号
expect_fail grt greenfn -M../milrow -D0/0 -N8/0.5 -R3 -Cds1 -OGRN
# 震中距列表不可包含逆序或重复值
expect_fail grt greenfn -M../milrow -D2/0 -N32/0.1 -R5,2 -OGRN
# 不可同时设置单深度和多深度参数
expect_fail grt greenfn -M../milrow -D2/0 -Ds1,2 -Dr0 -N32/0.1 -R5 -OGRN
# 未指定多深度参数对应的接收深度
expect_fail grt greenfn -M../milrow -Ds1,2 -N32/0.1 -R5 -OGRN
# 时间采样间隔不可为零或负数
expect_fail grt greenfn -M../milrow -D2/0 -N32/0 -R5 -OGRN

# 频带下限不可超过上限
expect_fail grt greenfn -M../milrow -D2/0 -N32/0.1 -R5 -H2/0.5 -OGRN
# 不可同时设置 FIM 和 SAFIM
expect_fail grt greenfn -M../milrow -D2/0 -N32/0.1 -R5 -L+l10+a1e-3 -OGRN
# 双自由边界可使用离散波数积分，但不可使用 SAFIM
grt greenfn -M../milrow -D2/0 -N16/1 -R20 -BfF -OGRN
expect_fail grt greenfn -M../milrow -D2/0 -N16/1 -R20 -BfF -L+a1e-2 -OGRN
# 液体夹层不可使用 SAFIM
expect_fail grt greenfn -M../fluid_guides -D1/2.5 -N16/1 -R10 -L+a1e-2+o10 -OGRN_fluid
# 海面为刚性边界时不可使用 SAFIM
expect_fail grt greenfn -M../seafloor -D5/0.1 -N16/1 -R20 -BrH -L+a1e-2 -OGRN_seafloor
# 海水模型底部为自由边界时不可使用 SAFIM
expect_fail grt greenfn -M../seafloor -D5/0.1 -N16/1 -R20 -BfF -L+a1e-2 -OGRN_seafloor

python -u test_greenfn.py

rm -rf GRN GRN_grtstats GRN_thin1 GRN_seafloor GRN_seafloor2 GRN_fluid GRN_killari
remove_test_files
