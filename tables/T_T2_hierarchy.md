# T2 Analytic hierarchy

| Tier | Analysis | Unit | Family and correction | Permitted claim | Source |
|---|---|---|---|---|---|
| Confirmatory | H1: pre-specified remedy, change in 0\|1 balanced error against shipped | patient cluster | F1, 4 tests (one per stratum), Holm at 0.05 | The remedy lowers 0\|1 balanced error beyond zero in a stratum; size read against the 0.05 margin without a test | PREREG s.6; ledger family F1 (confirmatory) |
| Pre-stated descriptive | Pre-specified remedy at 2\|3 and 3\|4 (harm panel); H2 severe under-grading, refit all four cuts minus remedy | patient cluster | D-HARM, D-H2; no test, no adjusted p | Direction and size with nested intervals; 2\|3 and 3\|4 only where the class count is adequate (DeepDRiD 3\|4 has a low class count) | PREREG s.3.7, s.6; ledger D-HARM, D-H2 (status exploratory) |
| Sensitivity | S1 and S2 eight graders; S3a equal image weight; S4 no end candidates; S5 alternative under-grading definition; S6 3,000 audit draws; S7 audit from the other camera; S8 audit size 25, 50, 200; S9 lowest cut only at 0\|1 | patient cluster | S1 to S9; no adjusted p | Whether the primary reading holds when one analysis choice changes; S3b not run | PREREG s.7; ledger families S1 to S9 (sensitivity) |
| Exploratory comparators | Refit all four cuts, affine score map, common shift, label-free shift, label-free quantile matching, constant majority grade at 0\|1, 2\|3, 3\|4 | patient cluster | X-COMP, D-SEC; no p | Hypotheses for a later confirmatory study; never a remedy claim | PREREG s.3.2, s.8; ledger X-COMP, D-SEC |
| Exploratory associations | X-MECH (gain against shipped error), X-DISC (discrimination against error left), X-CLIN (grade changes, severe under-grading, quadratic weighted kappa) | grader by stratum cell; patient cluster for X-CLIN | X-MECH, X-DISC, X-CLIN; no p, cells not independent | Descriptive association only; no mechanism is identified | ledger X-MECH, X-DISC, X-CLIN; runs/x-headroom-2026-11-25, runs/x-disc-2026-11-26 |

Tier names follow the pre-specified plan and the ledger status column. The 0.05 practical margin is a pre-specified reading, not a test.
