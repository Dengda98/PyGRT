#!/bin/bash

set -euo pipefail

# 文档展示等价的命令行用法，实际计算由 run.py 完成
: <<'CLI'
# BEGIN 1
grt greenfn -Mmilrow -D10/0 -N500/10 -R5000 -OGRN -S0,1,2,3,4,5
# END 1
CLI

python run.py
