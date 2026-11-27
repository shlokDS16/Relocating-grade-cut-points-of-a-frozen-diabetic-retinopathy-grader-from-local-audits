#!/bin/bash
# Constructed-data H1 / recoverability batch (one process at a time). Log: runs/verify-h1/batch.log
cd "$(dirname "$0")/../.." || exit 1
mkdir -p runs/verify-h1
run() { python analysis/verify/v_h1.py --stratum "$1" --delta "$2" --reps "$3" --R "${4:-150}" --B 1000 --out "runs/verify-h1/$1_d$2_R${4:-150}" >> runs/verify-h1/batch.log 2>&1; }
for s in DeepDRiD mBRSET; do :; done
run DeepDRiD 0.49 600; run DeepDRiD 0 300; run DeepDRiD 1.5 300
run mBRSET 0.61 600; run mBRSET 0 300; run mBRSET 1.5 300; run mBRSET 0.61 300 40
run Nikon 0.96 600; run Nikon 0 300; run Nikon 2.0 300
run Canon 0.96 600; run Canon 0 300; run Canon 2.0 300
echo ALLDONE >> runs/verify-h1/batch.log
