#!/bin/bash
# Round-4 verification at the production decision rule (B = 1,000, R_in = 10), constructed data, one process at a time.
# Order (M-A): null worlds first, then the BRSET plausible worlds (shared-BRSET family), then power in the two small strata, then M-C(d).
# Log: runs/verify-v4-batch.log. Seeds as in round 2 (v2_cover default seed 1).
cd "$(dirname "$0")/../.." || exit 1
L=runs/verify-v4-batch.log
mkdir -p runs/verify-v4-cover
cov() { python analysis/verify/v2_cover.py --stratum "$1" --delta "$2" --reps "$3" --B "${4:-1000}" --R_in "${5:-10}" --R 200 --out "runs/verify-v4-cover/$1_d$2_B${4:-1000}_Rin${5:-10}" >> $L 2>&1; echo "$1 $2 rc=$?" >> $L; }
cov DeepDRiD 0.49 200
cov mBRSET 0.61 200
cov Nikon 0.96 100
cov Canon 0.96 100
echo NULLS_DONE >> $L
cov Nikon 2.0 100
cov Canon 2.0 100
echo SHARED_DONE >> $L
cov DeepDRiD 1.5 200
cov mBRSET 1.5 200
echo POWER_DONE >> $L
cov Canon 0.96 100 300 30
echo ALLDONE4 >> $L
