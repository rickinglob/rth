#!/usr/bin/env bash
# Reproduces every number in the manuscript. Output is also written to results/.
set -e
cd "$(dirname "$0")/src"
mkdir -p ../data ../results
for s in 01_first_order_tests 02_second_order_deflection 03_shadow_isco_escape 04_eht_comparison 05_einstein_tensor 06_void_light_speed; do
  echo "=== $s ==="; python3 $s.py | tee ../results/$s.txt
done
