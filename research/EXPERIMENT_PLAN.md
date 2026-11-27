# EXPERIMENT_PLAN (FR-B-S04 lab-engineer, 2026-11-25, round 2: P3_CONTRACT C7, decisions D0013 and D0014) _v1

Read PROJECT.md first. Target journal: Frontiers in Medicine (Ophthalmology), Original Research. Spec: research/P3_CONTRACT.md C1 to C7 (C7 overrides); definitions: research/PREREG.md v0.2 s.3 and s.13.

## 1. Allow-lists
Read (inputs): `..\shared\scorebank\scores\convnext_tiny__pooled_public.parquet` (DeepDRiD rows only); `..\shared\scorebank\data_restricted\scores\convnext_tiny__pooled_public.parquet` (BRSET, mBRSET; in memory only);
`..\shared\scorebank\runs\RUN_TABLE.csv` and `..\shared\scorebank\runs\convnext_tiny__pooled_public__s0\scored.json` (read once by `data.write_frozen_cuts` into `results\frozen\source_cuts.csv`, asserted equal; the run then reads only the frozen CSV, A6);
`..\shared\scorebank\dup\dup_pairs_open.csv` and `..\shared\scorebank\data_restricted\dup_pairs_restricted.csv` (columns ds_a, pid_a, ds_b, pid_b, confirmed only; cluster ids, never written out).
Columns read from the score parquets (allow-list, A5, `design_constants.json`): dataset, patient_id, icdr_grade, camera, split_role, run_id, score. Never read: `DR_SDRG`, `grade_native`, any scheme column, SUSTech-SYSU rows, IDRiD, APTOS, DDR, `research\team\exams\keys\`.
Write (outputs): `runs\<id>\` only; `results\frozen\*.csv`; nothing under `..\shared\`; nothing under `paper\` except through exhibit generators that read `runs\` only. Every table write goes through `metrics.safe_to_csv` / `route_counts` (A11: counts 1-4 become S; identifier columns refused).
Rows: split_role == "external", ICDR present, patient id present, finite score. Clusters: confirmed duplicate pairs collapse (union-find); a cluster is confirmatory only if every member is non-dev, dev only if every member is dev, otherwise dropped and counted.

## 2. Label sources (data cards: `..\shared\scorebank\cards\DATA_CARDS.md`)
| set | ICDR field in the score bank | source column (card) |
|---|---|---|
| DeepDRiD | `icdr_grade` | `left_eye_DR_Level` / `right_eye_DR_Level` |
| BRSET | `icdr_grade` | `DR_ICDR` only; camera field splits Canon / Nikon |
| mBRSET | `icdr_grade` | `final_icdr` (adjudicated; 280 ungraded images dropped) |

## 3. Run order (one process at a time; CPU only; free RAM must stay above 2 GB, a process uses about 130 MB)
1. `python -m pytest tests/test_run_core.py` (35 tests, constructed data).
2. Constructed-data verification (C7.13): `analysis/verify/run_v2_batch.sh` (production-constant cost pass, nested coverage and H1 in four strata at two shifts each, H2 null and power), then `summarize_v2.py` (outputs `runs/verify-v2-*`, `runs/verify-h2-v2`, `runs/verify-v2-summary`).
3. `python tests/validate_dev.py` (dev slice only; the only real-data run before the freeze; output `runs/verify-dev-v2`).
4. Controller go needed: `data.write_pool_counts` (counts only) writes `results/frozen/pool_counts.csv`, the file A9 compares against; until it exists `run_confirm.py` stops at A9.
5. Controller: freeze. `freeze.build_manifest()` gives the JSON ({"files": {path: md5}}) for the required globs: PREREG, POWER, CLAIM_TYPES, EXPERIMENT_PLAN, `src/run/*.py`, `src/run/design_constants.json`, `tests/*.py`, `analysis/verify/*.py`, `results/frozen/*.csv`; written to `research/FREEZE_MANIFEST.json`.
6. `python src/run/run_confirm.py --out runs/confirm-<date>`: no R, B, R_in or seed on the command line (all in `design_constants.json`); refuses without the manifest.
7. Exploratory addendum (BH, named family; not in `run_confirm.py`): graders x seeds, budget sweep beyond n = 100, leave-one-camera-out, SUSTech.
8. Exhibit generators and `analysis/make_autonumbers.py` read `runs/` only (P4/P5, not built here).

## 4. Run directories and ledger write points
`runs/confirm-<date>/`: `results.csv` (stratum, n, rule, quantity, est, mc_se, lo, hi, lo90, hi90, p_two, gate_b), `h1_h2.json` (two-sided nested p per stratum, gate flags, Holm decision, paper-level pass, H2), `gates.json` (gate a, b, e per stratum, fallback shares per boundary, cluster and drop counts, resample redraws; small-cell routed), `meta.json` (git commit, input sha256 incl. frozen cuts, constants, seed, time).
Output rules (C7.7): 1|2 appears only as `cut_t2` values; no dL2, dSe2, dSp2; clinical reading = `chg01` (0|1 crossings per 1,000) and `chg_any` (aggregate), patient-level; `p_two` only for (rule_n, dL1).
Ledger keys for `tables/summary.csv` (fill_ledger.py --strict, controller): `h1.<stratum>.dL01.n100` (est, lo, hi, lo90, hi90, p_two), `h1.<stratum>.decision`, `h1.paperpass`, `h2.est|lo|hi|p`, `harm.<stratum>.dL3|dL4.n100`, `t1variant.<stratum>.dL1`, `chg01.<stratum>.n100`, `chg_any.<stratum>.n100`, `qwk.<stratum>.rule_n.n100`, `cut_t2.<stratum>.rule_n.n100`, `gate_a.<stratum>`, `gate_b.<stratum>.k3|k4`, `gate_e.<stratum>`, `fallback.<stratum>.k1..k4`.

## 5. Constants (frozen in `src/run/design_constants.json`)
Budgets 25, 50, 100, 200; primary n = 100; R_point = 1,000; B = 1,000; R_in = 10; seeds 20261126 (draw) and 20261127 (boot) through `SeedSequence([seed, crc32(purpose), crc32(stratum), n])`; alpha 0.05; 95 % and 90 % percentile intervals; offset grid -8 to 8 (161); affine a 0.5 to 2.0 (13), b -4 to 4 step 0.25; EM 500 iterations, tolerance 1e-10, 4,001-point grid; gate (a) 0.98, gate (b) 50 patients for k in {3, 4}, gate (e) < 5 % fallback at 0|1.

## 6. Compute budget (measured on constructed data at the production constants; `runs/verify-v2-prod/cost.csv`)
One cell (1,000 point draws + 1,000 x 10 nested draws, all nine rules): Canon-size (4,128 clusters) 43 to 45 s, Nikon-size (2,214) 25 to 26 s, mBRSET-size (951) 16 s, DeepDRiD-size (363) 11 s. Whole pass, 4 strata x 4 budgets: about 6.5 minutes (measured, 389 s), peak working set about 130 MB. DeepDRiD n = 200 redraws 50 resamples (fewer than n + 20 distinct clusters). The pass fits the 2 CPU-hour allowance about 18 times over; B = 2,000 would cost about 13 minutes.
