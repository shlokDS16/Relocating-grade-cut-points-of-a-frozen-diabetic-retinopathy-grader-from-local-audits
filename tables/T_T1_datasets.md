# T1 Datasets and strata

| Stratum or dataset | Dataset | Role | Camera or device | Grading scheme | Patients in pool | Images in pool | Source |
|---|---|---|---|---|---|---|---|
| BRSET-Canon | BRSET 1.0.2 | target stratum (confirmatory) | Canon camera | ICDR 0 to 4 (one labelling) | 4,145 | 7,948 | ledger t1.pool.<stratum>.scored_clusters, .images; camera and scheme: research/DATA_INVENTORY.md |
| BRSET-Nikon | BRSET 1.0.2 | target stratum (confirmatory) | Nikon camera | ICDR 0 to 4 (one labelling) | 2,263 | 4,290 | ledger t1.pool.<stratum>.scored_clusters, .images; camera and scheme: research/DATA_INVENTORY.md |
| mBRSET | mBRSET 1.0 | target stratum (confirmatory) | handheld device | ICDR 0 to 4 (one labelling) | 970 | 3,665 | ledger t1.pool.<stratum>.scored_clusters, .images; camera and scheme: research/DATA_INVENTORY.md |
| DeepDRiD | DeepDRiD | target stratum (confirmatory) | regular fundus camera | ICDR 0 to 4 (one labelling) | 377 | 1,508 | ledger t1.pool.<stratum>.scored_clusters, .images; camera and scheme: research/DATA_INVENTORY.md |
| DDR | DDR | grader training, selection, internal test | retinal fundus | ICDR 0 to 4 | not a target | 13,673 images (1,151 ungradable) | ledger t1.ddr.images, t1.ddr.n_ungradable |
| APTOS 2019 | APTOS 2019 | grader training and selection | retinal fundus | ICDR 0 to 4 | not a target | 3,662 images | ledger t1.aptos.images |
| IDRiD | IDRiD | grader training, selection, internal test | retinal fundus | ICDR 0 to 4 | not a target | 516 images | ledger t1.idrid.images |

Patients are patient clusters in the scored confirmatory pool; images are their images. S marks a count of 1 to 10. BRSET 1.0.2 and mBRSET 1.0 are credentialed; only aggregates are shown. Source datasets supplied the shipped grader and are not target strata.
