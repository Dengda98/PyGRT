#!/bin/bash 

set -euo pipefail

rm -rf KERNEL *.svg

# -----------------------------------------------------------------
# BEGIN KERNEL
# +w 控制虚频率，从而调整谱图中高亮部分的粗细
grt kernel -Mmod1 -D0.03/0 -F0/25/0.1+w2 -C0.1/0.6/5e-3 -OKERNEL
# END KERNEL
# -----------------------------------------------------------------

python run.py

# 打包本页文档、输入文件、脚本和运行结果
example=$(basename "$PWD")
rm -f "${example}.tar.gz"
tar -czf "../${example}.tar.gz" -C .. "$example"
mv "../${example}.tar.gz" .

rm -rf KERNEL
