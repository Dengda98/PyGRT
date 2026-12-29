#!/bin/bash

set -euo pipefail
source ../common.sh

cat > crust.nodes <<'EOF'
# Depth    Vp     Vs    Rho
      0   5.80   3.36   2.60
     10   6.00   3.50   2.65
     30   6.50   3.75   2.90
     30   8.00   4.40   3.30
     80   8.20   4.60   3.40
EOF

cat > ocean.nodes <<'EOF'
# Depth    Vp     Vs    Rho    Qp    Qs
      0   1.50   0.00   1.00  1000     0
      3   1.52   0.00   1.02  1100     0
seafloor
      3   5.80   3.36   2.60   400   200
     16   6.50   3.75   2.90   600   300
EOF

grt node2lay -h

# 节点剖分、间断面截断和液固界面
grt node2lay -Ncrust.nodes -H5 -D30 > crust.mod
grt travt -Mcrust.mod -D12/0 -R30
grt node2lay -Nocean.nodes -H5 -F6371 -D10

# 全球 1D 参考模型
grt node2lay -Nprem -H50 -F6371 > /dev/null
grt node2lay -NAK135 -H25 -D800 > /dev/null
grt node2lay -Nak135f -H25 -D800 > /dev/null
grt node2lay -Niasp91 -H25 -F6371 -D800 > flat.mod
grt travt -Mflat.mod -D12/0 -R30

# 首个节点深度必须为零
tail -n +3 crust.nodes > invalid.nodes
expect_fail grt node2lay -Ninvalid.nodes -H5
# 最大层厚必须为正数
expect_fail grt node2lay -Ncrust.nodes -H0
# -F 必须指定半径
expect_fail grt node2lay -Ncrust.nodes -H5 -F
# 原始末节点深度不能超过球体半径
expect_fail grt node2lay -Ncrust.nodes -H5 -F79 -D30

rm -f crust.nodes ocean.nodes invalid.nodes crust.mod flat.mod
