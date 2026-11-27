"""E3 P2 power sketch (S03, 2026-11-25): exact one-sided sign test of 'relocation raises under-grading' among severe patients,
and Clopper-Pearson widths. Pure arithmetic from DEV_SLICE / dev_slice_counts_v0.csv counts; no outcome data. Aggregates only."""
import numpy as np, csv
from scipy import stats
rng = np.random.default_rng(20261125); SIMS = 200000
def power(m, pd, pu, alpha=0.05):
    d = rng.binomial(m, pd, SIMS); up = rng.binomial(d, pu); p = stats.binom.sf(up - 1, d, 0.5)
    return (p <= alpha).mean()
rows = []
# confirmatory-slice patient counts (rest = 75 %) from runs/pilot_P2/dev_slice_counts_v0.csv
units = {"mbrset_max3_only": 18, "mbrset_max4": 54, "mbrset_sev_ge3": 72, "deepdrid_sev_ge3": 107, "brset_sev_ge3": 226, "brset_canon_max3": 26, "brset_nikon_max3": 11}
for name, m in units.items():
    for pd, pu in [(0.2, 0.8), (0.3, 0.8), (0.3, 0.9), (0.5, 0.8)]:
        pw = power(m, pd, pu); mc = np.sqrt(pw * (1 - pw) / SIMS)
        rows.append((name, m, pd, pu, round(pw, 3), round(mc, 4)))
    lo, hi = stats.beta.ppf(0.025, m / 2, m / 2 + 1), stats.beta.ppf(0.975, m / 2 + 1, m / 2)
    rows.append((name, m, "CP_halfwidth_at_0.5", "", round((hi - lo) / 2, 3), ""))
with open("runs/verify-e3-power-S03/power.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["unit", "m_patients", "p_discordant", "p_harm_given_discordant", "power_or_value", "mc_se"]); w.writerows(rows)
for r in rows: print(r)
print("Hoeffding m for mean 0 vs margin 0.05, width-2 diff, alpha .05:", 4 * np.log(20) / 0.05 ** 2)
