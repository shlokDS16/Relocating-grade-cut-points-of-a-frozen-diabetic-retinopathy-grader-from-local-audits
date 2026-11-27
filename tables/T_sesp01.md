# T_sesp01: sensitivity and specificity at the 0|1 boundary, shipped cut-point and relocated cut-point (display; n = 100 audit clusters)

Sensitivity = rate at which images with ICDR 1 or higher are graded 1 or higher; specificity = rate at which ICDR 0 images stay at 0; each rate is averaged within a patient, then over held-out patients (PREREG s.3.1).
Shipped and relocated levels are point values: the mean, over the 1,000 audit draws, of the rate on the held-out pool (no interval on a level).
Delta = relocated minus shipped, with the nested 95 % interval of the frozen run (runs/confirm-2026-11-25). Relocated level = shipped level + delta (checked to 1e-9).
Display only: not a hypothesis test; the pre-specified test is the balanced-error change (F1).

Source: runs\sesp01-2026-11-26\sesp01.csv (frozen pipeline code path reproduced; see its meta.json).

## Pre-specified remedy: refit lower two cuts, carry upper gaps

| Stratum | Shipped sens | Shipped spec | Relocated sens | Relocated spec | Change in sens [95 % interval] | Change in spec [95 % interval] |
|---|---|---|---|---|---|---|
| BRSET-Canon | 0.953 | 0.126 | 0.782 | 0.885 | -0.171 [-0.255, -0.108] | +0.759 [+0.709, +0.798] |
| BRSET-Nikon | 0.997 | 0.078 | 0.800 | 0.906 | -0.197 [-0.274, -0.125] | +0.828 [+0.780, +0.863] |
| mBRSET | 0.782 | 0.720 | 0.682 | 0.862 | -0.100 [-0.144, -0.058] | +0.142 [+0.094, +0.184] |
| DeepDRiD | 0.884 | 0.621 | 0.743 | 0.854 | -0.142 [-0.192, -0.097] | +0.233 [+0.176, +0.292] |

At the 0|1 boundary the pre-stated variant (refit lowest cut only) and the exploratory refit of all four cuts equal the pre-specified remedy by construction (PREREG s.3.2), so they are not repeated.

## Other rules (same layout; the label-free rules use no target labels)

| Stratum | Rule | Relocated sens | Relocated spec | Change in sens [95 % interval] | Change in spec [95 % interval] |
|---|---|---|---|---|---|
| BRSET-Canon | Common shift of all cuts | 0.913 | 0.531 | -0.041 [-0.085, -0.000] | +0.405 [+0.171, +0.593] |
| BRSET-Canon | Affine score map (exploratory) | 0.885 | 0.734 | -0.068 [-0.108, -0.038] | +0.607 [+0.483, +0.702] |
| BRSET-Canon | Label-free shift (EM) | 1.000 | 0.010 | +0.047 [+0.026, +0.070] | -0.116 [-0.125, -0.107] |
| BRSET-Canon | Label-free quantile matching | 1.000 | 0.015 | +0.047 [+0.026, +0.070] | -0.112 [-0.120, -0.103] |
| BRSET-Nikon | Common shift of all cuts | 0.940 | 0.506 | -0.057 [-0.106, -0.023] | +0.427 [+0.201, +0.663] |
| BRSET-Nikon | Affine score map (exploratory) | 0.919 | 0.708 | -0.078 [-0.118, -0.042] | +0.630 [+0.486, +0.733] |
| BRSET-Nikon | Label-free shift (EM) | 1.000 | 0.000 | +0.003 [+0.000, +0.010] | -0.078 [-0.088, -0.069] |
| BRSET-Nikon | Label-free quantile matching | 1.000 | 0.000 | +0.003 [+0.000, +0.010] | -0.078 [-0.087, -0.068] |
| mBRSET | Common shift of all cuts | 0.949 | 0.296 | +0.166 [+0.122, +0.210] | -0.424 [-0.502, -0.321] |
| mBRSET | Affine score map (exploratory) | 0.778 | 0.731 | -0.005 [-0.032, +0.022] | +0.011 [-0.038, +0.057] |
| mBRSET | Label-free shift (EM) | 0.920 | 0.425 | +0.137 [+0.106, +0.174] | -0.295 [-0.315, -0.275] |
| mBRSET | Label-free quantile matching | 0.912 | 0.463 | +0.130 [+0.100, +0.167] | -0.256 [-0.276, -0.238] |
| DeepDRiD | Common shift of all cuts | 0.833 | 0.681 | -0.052 [-0.106, +0.024] | +0.061 [-0.147, +0.192] |
| DeepDRiD | Affine score map (exploratory) | 0.820 | 0.740 | -0.064 [-0.097, -0.030] | +0.120 [+0.058, +0.180] |
| DeepDRiD | Label-free shift (EM) | 0.964 | 0.232 | +0.080 [+0.055, +0.112] | -0.388 [-0.434, -0.346] |
| DeepDRiD | Label-free quantile matching | 0.959 | 0.292 | +0.075 [+0.051, +0.105] | -0.329 [-0.371, -0.287] |
