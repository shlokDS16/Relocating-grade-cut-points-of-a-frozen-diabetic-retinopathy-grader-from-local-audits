"""Constructed (synthetic) data for tests and verification. Nothing here reads real data; no output is committed as a result.

World: five ICDR grades, patients with 1 or 2 images (eyes), image grade equal to the patient grade with probability
p_same, otherwise drawn from the prevalence. Score = mu[grade] + off[grade] + patient effect + noise. The source cut for
boundary k is the Youden-optimal cut of the source world (PREV_SRC, off = 0), so a target world with off != 0 or another
prevalence has moved optimal cuts, and (PREV_SRC, off = 0) is the no-shift world.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "src", "run"))
from metrics import Pool  # noqa: E402

MU = np.array([-1.6, 0.1, 2.5, 3.8, 5.3])
SD = 1.5
PREV_SRC = np.array([0.5, 0.15, 0.15, 0.1, 0.1])
PREV_BRSET = np.array([0.930, 0.011, 0.032, 0.004, 0.023])      # image shares, DEV_SLICE.md BRSET row (counts withheld, OI-017)
PREV_MBRSET = np.array([0.739, 0.055, 0.139, 0.025, 0.043])      # image shares, DEV_SLICE.md mBRSET row (counts withheld, OI-017)
PREV_DEEP = np.array([0.467, 0.103, 0.178, 0.174, 0.079])        # DEV_SLICE.md DeepDRiD row (226/50/86/84/38 of 484)


def make_patients(rng, N, prev, off=None, mu=MU, sd=SD, pat_sd=0.5, p2=0.9, p_same=0.8):
    off = np.zeros(5) if off is None else np.asarray(off, float)
    prev = np.asarray(prev, float) / np.sum(prev)
    g = rng.choice(5, N, p=prev)
    two = rng.random(N) < p2
    pid = np.concatenate([np.arange(N), np.arange(N)[two]])
    y1 = g
    y2 = np.where(rng.random(two.sum()) < p_same, g[two], rng.choice(5, two.sum(), p=prev))
    y = np.concatenate([y1, y2])
    eff = rng.normal(0, pat_sd, N)
    s = mu[y] + off[y] + eff[pid] + rng.normal(0, sd, len(y))
    return s, y, pid


def make_pool(rng, N, prev, off=None, **kw):
    s, y, pid = make_patients(rng, N, prev, off, **kw)
    return Pool(s, y, pid.astype(str))


def population_cuts(prev, off=None, N=60000, seed=424242):
    """Per-boundary Youden-optimal cuts of a world (large constructed population); the 'truth' of a relocation."""
    from rules import Audit
    pool = make_pool(np.random.default_rng(seed), N, prev, off)
    aud = Audit(pool, np.arange(pool.N))
    return np.array([aud.best_cut(k, 0.0) for k in (1, 2, 3, 4)])


# Source cuts of the constructed source world (prevalence PREV_SRC, no offsets): its Youden-optimal cuts, so that the
# shipped cut is optimal in the source world and "no shift" is a true null for relocation.
SRC = population_cuts(PREV_SRC)
