# T6 Sensitivity analyses S1 to S9

| Item | Stratum | Change made | Result | Source |
|---|---|---|---|---|
| S1 and S2 | BRSET-Canon | eight graders (five ConvNeXt-T seeds, three other backbones) | 0\|1 gain 0.126 to 0.314; interval excludes 0 for 8 of 8 graders | runs/sens-summary-2026-11-25/S1S2.csv |
| S1 and S2 | BRSET-Nikon | eight graders (five ConvNeXt-T seeds, three other backbones) | 0\|1 gain 0.106 to 0.334; interval excludes 0 for 8 of 8 graders | runs/sens-summary-2026-11-25/S1S2.csv |
| S1 and S2 | mBRSET (handheld) | eight graders (five ConvNeXt-T seeds, three other backbones) | 0\|1 gain -0.008 to 0.029; interval excludes 0 for 2 of 8 graders | runs/sens-summary-2026-11-25/S1S2.csv |
| S1 and S2 | DeepDRiD | eight graders (five ConvNeXt-T seeds, three other backbones) | 0\|1 gain 0.041 to 0.176; interval excludes 0 for 8 of 8 graders | runs/sens-summary-2026-11-25/S1S2.csv |
| S3a | BRSET-Canon | equal image weight | 0\|1 change -0.301 [-0.325, -0.269] against primary -0.294 | runs/sens-summary-2026-11-25/S3S9.csv |
| S3a | BRSET-Nikon | equal image weight | 0\|1 change -0.321 [-0.350, -0.287] against primary -0.316 | runs/sens-summary-2026-11-25/S3S9.csv |
| S3a | mBRSET (handheld) | equal image weight | 0\|1 change -0.026 [-0.040, -0.011] against primary -0.021 | runs/sens-summary-2026-11-25/S3S9.csv |
| S3a | DeepDRiD | equal image weight | 0\|1 change -0.057 [-0.082, -0.036] against primary -0.046 | runs/sens-summary-2026-11-25/S3S9.csv |
| S4 | BRSET-Canon | no end candidates | 0\|1 change -0.294 [-0.319, -0.261] against primary -0.294 | runs/sens-summary-2026-11-25/S3S9.csv |
| S4 | BRSET-Nikon | no end candidates | 0\|1 change -0.316 [-0.347, -0.282] against primary -0.316 | runs/sens-summary-2026-11-25/S3S9.csv |
| S4 | mBRSET (handheld) | no end candidates | 0\|1 change -0.021 [-0.036, -0.005] against primary -0.021 | runs/sens-summary-2026-11-25/S3S9.csv |
| S4 | DeepDRiD | no end candidates | 0\|1 change -0.046 [-0.071, -0.022] against primary -0.046 | runs/sens-summary-2026-11-25/S3S9.csv |
| S5 | BRSET | under-graded = predicted below 3 for true grade 3 or more | difference -0.479 [-0.570, -0.364] against primary -0.541 | ledger s5.brset.severe.refit_free_minus_rule_n.n100.mean_D; S3S9.csv |
| S6 | BRSET-Canon | 3,000 audit draws | 0\|1 change -0.294 against primary -0.294 (interval unchanged) | S3S9.csv; ledger s6.* |
| S7 | BRSET-Canon | audit from the other camera | 0\|1 change -0.298 [-0.323, -0.267] against primary -0.294 | S3S9.csv; ledger s7.* |
| S6 | BRSET-Nikon | 3,000 audit draws | 0\|1 change -0.317 against primary -0.316 (interval unchanged) | S3S9.csv; ledger s6.* |
| S7 | BRSET-Nikon | audit from the other camera | 0\|1 change -0.306 [-0.338, -0.268] against primary -0.316 | S3S9.csv; ledger s7.* |
| S8 | BRSET-Canon | audit size 25, 50, 200 | 0\|1 gain 0.203, 0.264, 0.305; interval excludes 0 at every audit size | ledger s8.brset_canon.b01.rule_n.n{25,50,200}.dL |
| S9 | BRSET-Canon | lowest cut only in place of the remedy at 0\|1 | 0\|1 change -0.294, equal to the primary by construction | ledger s9.brset_canon.b01.rule_t1.n100.dL |
| S8 | BRSET-Nikon | audit size 25, 50, 200 | 0\|1 gain 0.221, 0.285, 0.332; interval excludes 0 at every audit size | ledger s8.brset_nikon.b01.rule_n.n{25,50,200}.dL |
| S9 | BRSET-Nikon | lowest cut only in place of the remedy at 0\|1 | 0\|1 change -0.316, equal to the primary by construction | ledger s9.brset_nikon.b01.rule_t1.n100.dL |
| S8 | mBRSET (handheld) | audit size 25, 50, 200 | 0\|1 gain 0.006, 0.017, 0.023; interval includes 0 at n = 25, 50 | ledger s8.mbrset.b01.rule_n.n{25,50,200}.dL |
| S9 | mBRSET (handheld) | lowest cut only in place of the remedy at 0\|1 | 0\|1 change -0.021, equal to the primary by construction | ledger s9.mbrset.b01.rule_t1.n100.dL |
| S8 | DeepDRiD | audit size 25, 50, 200 | 0\|1 gain 0.037, 0.042, 0.048; interval excludes 0 at every audit size | ledger s8.deepdrid.b01.rule_n.n{25,50,200}.dL |
| S9 | DeepDRiD | lowest cut only in place of the remedy at 0\|1 | 0\|1 change -0.046, equal to the primary by construction | ledger s9.deepdrid.b01.rule_t1.n100.dL |
| S3b | all | patient-level classification by maximum image score | not run (DECISIONS D0019) | research/DECISIONS.md |

All items concern the pre-specified remedy unless stated; no adjusted p. Change = rule minus shipped (negative = lower error); gain = its negative.
