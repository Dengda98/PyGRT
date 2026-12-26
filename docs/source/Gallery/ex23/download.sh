#!/bin/bash

set -euo pipefail

# Use the same USGS product version as in ex19 to avoid mixing releases
url="https://earthquake.usgs.gov/product/finite-fault/us6000tkt2_1/us/1787347333870"
for file in basic_inversion.param moment_rate.mr; do
    if [[ ! -f "$file" ]]; then
        curl -fLsS --retry 3 "$url/$file" -o "$file"
    fi
done

grt faultconvert -Fp/basic_inversion.param -C-8.3101/121.3517 -Ofault.inr
