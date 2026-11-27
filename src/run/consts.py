"""Frozen constants (design_constants.json) and keyed seeds (P3_CONTRACT C7.10)."""
import json
import zlib
from pathlib import Path

import numpy as np

_PATH = Path(__file__).resolve().parent / "design_constants.json"
_C = None


def C():
    global _C
    if _C is None:
        _C = json.loads(_PATH.read_text(encoding="utf-8"))
    return _C


def rng_for(purpose, stratum, n):
    """Generator keyed by (purpose, stratum, n): independent of loop order. purpose 'draw' or 'boot' picks the base seed."""
    base = C()["seed_draw"] if purpose == "draw" else C()["seed_boot"]
    ss = np.random.SeedSequence([int(base), zlib.crc32(purpose.encode()), zlib.crc32(str(stratum).encode()), int(n)])
    return np.random.default_rng(ss)
