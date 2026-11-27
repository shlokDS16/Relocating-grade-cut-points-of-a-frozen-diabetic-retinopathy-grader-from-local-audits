#!/bin/bash
# Round-2 constructed-data verification (C7.13), one process at a time. Log: runs/verify-v2-batch.log
cd "$(dirname "$0")/../.." || exit 1
L=runs/verify-v2-batch.log
mkdir -p runs/verify-v2-cover
cov() { python analysis/verify/v2_cover.py --stratum "$1" --delta "$2" --reps "$3" --B 300 --R_in 10 --R 200 --out "runs/verify-v2-cover/$1_d$2" >> $L 2>&1; }
python analysis/verify/v2_prod.py > runs/verify-v2-prod.console.txt 2>&1; echo "prod rc=$?" >> $L
cov DeepDRiD 0.49 200; cov DeepDRiD 1.5 200
cov mBRSET 0.61 200; cov mBRSET 1.5 200
cov Nikon 0.96 200; cov Nikon 2.0 200
cov Canon 0.96 200; cov Canon 2.0 200
python analysis/verify/v2_h2.py --reps 200 --reps_power 100 > runs/verify-h2-v2.console.txt 2>&1; echo "h2 rc=$?" >> $L
echo ALLDONE3 >> $L
