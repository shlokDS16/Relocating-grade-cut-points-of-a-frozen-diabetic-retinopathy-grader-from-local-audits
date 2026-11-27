"""Statistician P3 prospective MDE (2026-11-25). Counts only, from runs/pilot_P2/dev_slice_counts_v0.csv 'rest' rows (75 % confirmatory pool).
No scores, no outcomes. Conservative: Se = Sp = 0.5 variance, independent rules (rho = 0), evaluation-side noise only (audit draws averaged)."""
import csv, json, numpy as np
from scipy import stats
rng = np.random.default_rng(20261125); SIMS = 200000
# stratum: (patients, pat_max0, max1, max2, max3, max4). Read from the local data-audit file (not deposited, OI-017 PRE-5c) so that no
# exact pre-merge BRSET count is kept in code; values are identical to the tuples this script held before 2026-11-25 18:2x.
_A = json.load(open("research/audit_P3/data_audit_counts.json", encoding="utf-8"))
_SRC = {"brset_canon": ("brset", "brset_canon"), "brset_nikon": ("brset", "brset_nikon"), "mbrset": ("mbrset", "mbrset"), "deepdrid": ("deepdrid", "deepdrid")}
rest = {k: (int(_A[a]["strata"][b]["rest"]["patients"]), *[int(x) for x in _A[a]["strata"][b]["rest"]["pat_maxgrade_0_4"]]) for k, (a, b) in _SRC.items()}
rows = []
zc = stats.norm.isf(0.05 / 2 / 4); z80 = stats.norm.ppf(0.8)   # two-sided alpha 0.05, Holm-worst step 0.0125 (v0.2, C7.1)
for name, (N, m0, m1, m2, m3, m4) in rest.items():
    for n in (25, 50, 100, 200):
        f = (N - n) / N
        npos, nneg = (N - m0) * f, m0 * f
        sd = 0.5 * np.sqrt(0.25 / npos + 0.25 / nneg)
        sd_diff = np.sqrt(2) * sd
        rows.append(("H1_L01", name, n, round(N - n), round(npos), round(nneg), round(sd_diff, 4), round((zc + z80) * sd_diff, 4)))
def power(m, pd, pu, alpha):
    d = rng.binomial(m, pd, SIMS); up = rng.binomial(d, pu)
    p1 = stats.binom.sf(up - 1, d, 0.5); p2 = np.minimum(1, 2 * np.minimum(p1, stats.binom.cdf(up, d, 0.5)))
    return (p2 <= alpha).mean()
for pd, pu in []:  # v0.2: patient-level sign test withdrawn (red team F1); rows kept out
    pw = power(226, pd, pu, 0.05); rows.append(("H2_signtest_two_sided_0.05", "brset_pooled_sev_ge3", 100, 226, pd, pu, round(pw, 3), round(np.sqrt(pw * (1 - pw) / SIMS), 4)))
with open("runs/verify-e3-power-P3/power_mde_v02.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["family", "unit", "n_audit_or_m", "heldout_or_m", "npos_or_pd", "nneg_or_pu", "sd_diff_or_power", "mde_or_mcse"]); w.writerows(rows)
for r in rows: print(r)
