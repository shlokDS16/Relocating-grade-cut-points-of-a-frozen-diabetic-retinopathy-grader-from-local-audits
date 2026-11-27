# T4 Harm panel

| Stratum | Boundary or outcome | Shipped balanced error | Pre-specified remedy: change (95 % interval) | Refit all four cuts (exploratory): change (95 % interval) | Class count | Source |
|---|---|---|---|---|---|---|
| BRSET-Canon | 2\|3 | 0.243 | 0.101 [0.068, 0.133] | -0.123 [-0.176, -0.054] | adequate class count | ledger d.brset_canon.b23.rule_n.n100.dL, x.brset_canon.b23.refit_free.n100.dL, d.brset_canon.b23.shipped.n100.L_shipped |
| BRSET-Canon | 3\|4 | 0.321 | 0.059 [0.034, 0.087] | -0.182 [-0.242, -0.104] | adequate class count | ledger d.brset_canon.b34.rule_n.n100.dL, x.brset_canon.b34.refit_free.n100.dL, d.brset_canon.b34.shipped.n100.L_shipped |
| BRSET-Nikon | 2\|3 | 0.251 | 0.103 [0.065, 0.144] | -0.122 [-0.188, -0.065] | adequate class count | ledger d.brset_nikon.b23.rule_n.n100.dL, x.brset_nikon.b23.refit_free.n100.dL, d.brset_nikon.b23.shipped.n100.L_shipped |
| BRSET-Nikon | 3\|4 | 0.335 | 0.055 [0.024, 0.090] | -0.188 [-0.266, -0.120] | adequate class count | ledger d.brset_nikon.b34.rule_n.n100.dL, x.brset_nikon.b34.refit_free.n100.dL, d.brset_nikon.b34.shipped.n100.L_shipped |
| mBRSET (handheld) | 2\|3 | 0.397 | 0.036 [0.013, 0.058] | -0.250 [-0.297, -0.207] | adequate class count | ledger d.mbrset.b23.rule_n.n100.dL, x.mbrset.b23.refit_free.n100.dL, d.mbrset.b23.shipped.n100.L_shipped |
| mBRSET (handheld) | 3\|4 | 0.433 | 0.009 [-0.000, 0.022] | -0.293 [-0.342, -0.238] | adequate class count | ledger d.mbrset.b34.rule_n.n100.dL, x.mbrset.b34.refit_free.n100.dL, d.mbrset.b34.shipped.n100.L_shipped |
| DeepDRiD | 2\|3 | 0.331 | 0.066 [0.042, 0.091] | -0.179 [-0.219, -0.142] | adequate class count | ledger d.deepdrid.b23.rule_n.n100.dL, x.deepdrid.b23.refit_free.n100.dL, d.deepdrid.b23.shipped.n100.L_shipped |
| DeepDRiD | 3\|4 | 0.211 | 0.020 [-0.004, 0.049] | -0.027 [-0.086, 0.022] | low class count | ledger d.deepdrid.b34.rule_n.n100.dL, x.deepdrid.b34.refit_free.n100.dL, d.deepdrid.b34.shipped.n100.L_shipped |
| BRSET-Canon | severe images under-graded | - | 0.135 [0.081, 0.195] | -0.408 [-0.534, -0.236] |  | ledger x.brset_canon.severe.{rule_n,refit_free}.n100.dU |
| BRSET-Nikon | severe images under-graded | - | 0.145 [0.077, 0.220] | -0.394 [-0.561, -0.250] |  | ledger x.brset_nikon.severe.{rule_n,refit_free}.n100.dU |
| mBRSET (handheld) | severe images under-graded | - | 0.035 [0.009, 0.065] | -0.663 [-0.754, -0.553] |  | ledger x.mbrset.severe.{rule_n,refit_free}.n100.dU |
| DeepDRiD | severe images under-graded | - | 0.132 [0.086, 0.177] | -0.516 [-0.600, -0.439] |  | ledger x.deepdrid.severe.{rule_n,refit_free}.n100.dU |

Change = rule minus shipped; negative = lower error. The pre-specified remedy is pre-stated descriptive at 2|3 and 3|4; Refit all four cuts is exploratory. Severe rows: change in the share of severe images graded below their true grade.
