# T3 H1, confirmatory

| Stratum | Shipped 0|1 balanced error | Gain (95 % interval) | 90 % interval | p (two-sided) | p (Holm) | Balanced-error reading | Against the 0.05 margin | Source |
|---|---|---|---|---|---|---|---|---|
| BRSET-Canon | 0.460 | 0.294 [0.261, 0.319] | [0.267, 0.315] | 0.002 | 0.008 | lower balanced error | whole interval above 0.05 | ledger h1.brset_canon.b01.rule_n.n100.{dL,dL.p_two,dL.p_holm,decision}, d.brset_canon.b01.shipped.n100.L_shipped; 90 % interval: runs/confirm-2026-11-25/results.csv (lo90, hi90) |
| BRSET-Nikon | 0.462 | 0.316 [0.282, 0.347] | [0.289, 0.343] | 0.002 | 0.008 | lower balanced error | whole interval above 0.05 | ledger h1.brset_nikon.b01.rule_n.n100.{dL,dL.p_two,dL.p_holm,decision}, d.brset_nikon.b01.shipped.n100.L_shipped; 90 % interval: runs/confirm-2026-11-25/results.csv (lo90, hi90) |
| mBRSET (handheld) | 0.249 | 0.021 [0.005, 0.036] | [0.008, 0.034] | about 0.01 | about 0.01 | lower balanced error | whole interval below 0.05 | ledger h1.mbrset.b01.rule_n.n100.{dL,dL.p_two,dL.p_holm,decision}, d.mbrset.b01.shipped.n100.L_shipped; 90 % interval: runs/confirm-2026-11-25/results.csv (lo90, hi90) |
| DeepDRiD | 0.247 | 0.046 [0.022, 0.071] | [0.025, 0.066] | 0.002 | 0.008 | lower balanced error | interval includes 0.05 | ledger h1.deepdrid.b01.rule_n.n100.{dL,dL.p_two,dL.p_holm,decision}, d.deepdrid.b01.shipped.n100.L_shipped; 90 % interval: runs/confirm-2026-11-25/results.csv (lo90, hi90) |

Gain = fall in 0|1 balanced error for the pre-specified remedy (refit lower two cuts, carry upper gaps) after an audit of 100 patients; intervals from the nested patient-cluster bootstrap (B = 1,000). Holm over four strata. The two BRSET strata share one site and one labeller.
