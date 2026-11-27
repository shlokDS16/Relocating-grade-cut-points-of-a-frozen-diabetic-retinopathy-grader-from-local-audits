#!/bin/bash
# Second constructed-data batch plus the dev-slice validation (one process at a time). Log: runs/verify-batch2.log
cd "$(dirname "$0")/../.." || exit 1
L=runs/verify-batch2.log
python tests/validate_dev.py --R 300 --out runs/verify-dev > runs/verify-dev.console.txt 2>&1; echo "validate_dev rc=$?" >> $L
python analysis/verify/v_nested.py --stratum DeepDRiD --delta 0.49 --reps 120 --B 120 --Rin 8 --out runs/verify-nested/DeepDRiD_d0.49 > runs/verify-nested_a.txt 2>&1; echo "nested a rc=$?" >> $L
python analysis/verify/v_nested.py --stratum DeepDRiD --delta 1.5 --reps 120 --B 120 --Rin 8 --out runs/verify-nested/DeepDRiD_d1.5 > runs/verify-nested_b.txt 2>&1; echo "nested b rc=$?" >> $L
python analysis/verify/v_accept.py --reps 2000 --out runs/verify-accept > runs/verify-accept.console.txt 2>&1; echo "accept rc=$?" >> $L
python analysis/verify/v_gateb.py --reps 60 --out runs/verify-gateb > runs/verify-gateb.console.txt 2>&1; echo "gateb rc=$?" >> $L
python analysis/verify/v_h2.py --reps 150 --R 150 --out runs/verify-h2 > runs/verify-h2.console.txt 2>&1; echo "h2 rc=$?" >> $L
echo ALLDONE2 >> $L
