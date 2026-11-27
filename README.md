# Relocating grade cut-points of a frozen diabetic retinopathy grader from local audits: a pre-specified three-dataset study

Code, fixed-in-advance analysis plan and aggregate results for the manuscript above (Frontiers in Medicine, Ophthalmology, Original Research).
Authors: Aryan Hundia, Shlok Goenka, Jayashree J (corresponding) and Vijayashree J, School of Computer Science and Engineering, Vellore Institute of Technology, India. GitHub: https://github.com/shlokDS16/Relocating-grade-cut-points-of-a-frozen-diabetic-retinopathy-grader-from-local-audits. Zenodo archive: https://doi.org/10.5281/zenodo.24578840. Licence: MIT (see `LICENSE`).

## What the study is

A frozen five-grade (ICDR 0-4) diabetic retinopathy grader is moved to a new site. The study asks whether a small local audit of graded
patients can relocate the grader's grade cut-points and reduce balanced error at the 0|1 boundary (primary hypothesis H1, four pre-specified
tests, Holm correction), and describes severe under-grading in BRSET (H2, a descriptive estimate with no test). Strata: BRSET-Canon, BRSET-Nikon,
mBRSET and DeepDRiD. Audits of 25, 50, 100 (primary) and 200 patients are drawn repeatedly; intervals come from a nested, patient-disjoint
bootstrap. Everything outside the four confirmatory tests is labelled exploratory or sensitivity in `tables/summary.csv` (column `status`).

The plan `research/PREREG.md` is a fixed-in-advance, time-stamped project file. It is not a registry record. `research/DEVIATIONS.md` and
`research/DEVIATIONS_POST.md` list every departure from it, including those made after the freeze.

## Contents

| Path | Content |
|---|---|
| `src/run/` | confirmatory pipeline (data handling, design, rules, metrics, entry point `run_confirm.py`, constants in `design_constants.json`) |
| `src/tables/`, `src/figures/` | table, number and figure generators; they read only the result ledger |
| `analysis/exploratory/`, `analysis/sensitivity/`, `analysis/verify/` | exploratory runs, sensitivity runs, synthetic-truth verification of the estimator, bootstrap and power |
| `analysis/ledger/` | `write_ledger.py` (builds `tables/summary.csv`), `record_env.py` |
| `tests/` | unit tests of the core code and the number emitter |
| `research/` | `PREREG.md`, `POWER.md`, `CLAIM_TYPES.md`, `EXPERIMENT_PLAN.md`, `FREEZE_MANIFEST.json`, `FREEZE_MANIFEST_ADDENDUM_2026-11-26.json`, `DEVIATIONS.md`, `DEVIATIONS_POST.md` |
| `results/frozen/` | the three frozen design files (cluster counts per stratum, all above 10; source cut-points; sha256 of the input files, hashes only) |
| `tables/` | result tables as CSV and Markdown and the ledger `summary.csv` (aggregates only) |
| `requirements.txt`, `environment.json`, `environment-pip-freeze-full.txt` | environment record (below) |
| `EXCLUDED_FROM_REPO.md` | what the repository leaves out and why |

## Hashes of the frozen documents (SHA-256)

```
fac36a0bf250829716ac599061109f7300a9fc2ac5803a3e64008af19e301dcf  research/PREREG.md
b0cff72973b3a9f9578aef5458cc9985617255177345fbc72a245cbf192331c0  research/FREEZE_MANIFEST.json
68b66f98278e726ff2d7b81fa903849dfe1fb0262c1f22f162039ad339595d47  research/FREEZE_MANIFEST_ADDENDUM_2026-11-26.json
```

`FREEZE_MANIFEST.json` lists the MD5 of each frozen file as recorded at the freeze on 2026-11-25 18:18 IST. The copies in this repository match
those MD5 values for every frozen file that is present (checked 2026-11-27). The freeze manifest also lists `results/frozen/*.csv`, which are included.
The addendum records the one file added after the freeze under a frozen glob (`tests/test_make_numbers_tex.py`).

## Data access

- BRSET 1.0.2 and mBRSET 1.0: PhysioNet, credentialed access under the PhysioNet Data Use Agreement. No row-level data, image identifier, image or
  per-patient score from either set is in this repository; only aggregate statistics, with any count of 1 to 10 patients (including counts
  derived by difference) shown as `S`.
- DeepDRiD, IDRiD and DDR: public, from their publishers. SUSTech-SYSU: public from its publisher.
- APTOS 2019: used to train and select graders only. Its licence terms were not verified; nothing derived from APTOS is included here.

## Rerunning

1. Obtain credentialed access to BRSET and mBRSET from PhysioNet and the public sets from their publishers. Place them where `src/run/data.py` expects them.
2. The graders (ConvNeXt-Tiny, EfficientNetV2-S, DINOv2 ViT-B, RETFound; eight graders over backbone and seed) were trained and scored in a separate score-bank
   project. Its per-image score files are row-level and are not deposited. `src/run/data.py` reads them from `shared/scorebank` next to the project root
   and checks them against `results/frozen/inputs_sha256.csv`. Model weights are not deposited either. A rerun therefore needs the graders to be retrained
   or the score files to be obtained from the authors under the data agreements.
3. Create the environment: `python -m pip install -r requirements.txt` (Python 3.14.3; versions in `environment.json`).
4. Tests: `python -m pytest tests`.
5. Confirmatory run: `python src/run/run_confirm.py --out runs/<id>` (refuses to run unless every frozen file matches `research/FREEZE_MANIFEST.json`).
6. Sensitivity and exploratory runs in `analysis/`; then `python analysis/ledger/write_ledger.py` rebuilds `tables/summary.csv`; `src/tables/` and `src/figures/` build the exhibits.

Known limits of this deposit: the figure scripts call an overlap-check helper (`fig_overlap`) kept in the authors' local tooling, which is not included;
the exploratory and verification scripts expect the run directories of the original project (`runs/...`), which are not deposited; some scripts use
Windows path separators.

## Environment

`requirements.txt` pins the third-party packages the code imports, read with `importlib.metadata` from the interpreter that ran the study
(`C:\Python314\python.exe`, Python 3.14.3): Pillow, matplotlib, numpy, pandas, pyarrow, psutil, pytest, scipy. `environment.json` is the record written by
`analysis/ledger/record_env.py` on 2026-11-26. `environment-pip-freeze-full.txt` is the full `pip freeze` of that interpreter on 2026-11-27 (a general-purpose
environment; most packages are not used by this study).
