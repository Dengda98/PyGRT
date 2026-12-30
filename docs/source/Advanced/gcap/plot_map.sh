#!/bin/bash

set -euo pipefail
trap 'rm -f map.pdf stations.dat tensor.dat' EXIT

python extract_map.py

gmt begin map pdf
    gmt makecpt -Csteelblue,lightblue,215/231/199,wheat,tan,snow -T-4000,-1,0,800,2200,4000 -Z -D
    gmt grdimage @earth_relief_15s_p -R-123/-119/35/38.5 -JM16c -C -I+ne0.5 -Baf
    gmt plot stations.dat -St0.53c -Gnavy -W0.8p,white
    gmt text stations.dat -F+f13p,Helvetica-Bold,navy+jBC -D0/0.38c -Gwhite@15
    gmt meca tensor.dat -Sm1.6c+m -A+o1.4c/1.2c+s0.34c+p1.25p -Gfirebrick -Ewhite -W1p
gmt end

pdf2svg map.pdf map.svg
