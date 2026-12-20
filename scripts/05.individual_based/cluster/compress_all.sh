#!/bin/bash
# Author: Andrei Papkou (aapsonn@gmail.com)
# Compress the raw simuPOP output, one .tar.xz per condition (run on the cluster in ~/simul_test).
# Result: out_data/06.individual_based_simul_de/raw_simulations/<condition>.tar.xz (+ .md5), on Zenodo.
cd ~/simul_test
for c in n100m1e-4 n100m1e-3 n100m1e-2 n1000m1e-5 n1000m1e-4 n1000m1e-3 n10000m1e-6 n10000m1e-5 n10000m1e-4; do
  echo "$(date)  start $c ($(du -sh "$c" | cut -f1))"
  tar cf - "$c" | xz -9 -T 8 > "archive/$c.tar.xz.part" \
    && mv "archive/$c.tar.xz.part" "archive/$c.tar.xz" \
    && (cd archive && md5sum "$c.tar.xz" > "$c.tar.xz.md5") \
    && xz -t "archive/$c.tar.xz" \
    && echo "$(date)  done  $c ($(du -sh "archive/$c.tar.xz" | cut -f1))"
done
