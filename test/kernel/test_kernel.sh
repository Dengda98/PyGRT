#!/bin/bash

set -euo pipefail
source ../common.sh

grt kernel -h
grt ker2asc -h
grt kernel -M../thin1 -D0.03/0 -F0/1/0.5 -C0.1 -OKERNEL
grt kernel -M../thin1 -D0.03/0 -F0/1/0.5+w1 -C0.2/2/0.2 -BrH -e -P2 -OKERNEL
grt kernel -M../seafloor -D5/0.1 -F0/0.1/0.05 -C0.5 -OKERNEL

# ker2asc 分别读取按相速度和波数采样的核函数
grt ker2asc KERNEL/thin1_0.03_0/C_0000_* > kernel.txt
grt greenfn -M../milrow -D2/2 -N8/0.1 -R5 -S1 -OGRN -s
grt ker2asc GRN_grtstats/milrow_2_2/K_0001_* > kernel.txt

# 频率采样间隔不可为零或负数
expect_fail grt kernel -M../thin1 -D0.03/0 -F0/1/0 -C0.1 -OKERNEL
# 相速度采样间隔不可为零或负数
expect_fail grt kernel -M../thin1 -D0.03/0 -F0/1/0.5 -C0 -OKERNEL
# 输入的积分统计文件不存在
expect_fail grt ker2asc missing

rm -rf KERNEL GRN GRN_grtstats kernel.txt
