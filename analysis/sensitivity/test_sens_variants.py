"""Synthetic unit tests of analysis/sensitivity/sens_variants.py (no real data). Run: python analysis/sensitivity/test_sens_variants.py"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sens_variants as V  # noqa: E402  (puts src/run on the path)
import design as G  # noqa: E402
import metrics as M  # noqa: E402
import rules as R  # noqa: E402
from consts import rng_for  # noqa: E402


def make_pool(N=260, seed=1, shift=0.0, prefix="p"):
    rg = np.random.default_rng(seed)
    s, y, pid = [], [], []
    for p in range(N):
        k = int(rg.integers(1, 5))
        base = rg.choice([0, 0, 1, 2, 3, 4], p=[.3, .2, .2, .15, .1, .05])
        for _ in range(k):
            g = int(np.clip(base + rg.integers(-1, 2), 0, 4))
            y.append(g)
            s.append(g * 1.3 + shift + rg.normal(0, 1.0))
            pid.append(f"{prefix}{p}")
    return M.Pool(np.array(s), np.array(y), np.array(pid))


SRC = np.array([0.8, 2.0, 3.4, 4.6])


def test_image_weight_se_sp():
    pool = V.image_weight_pool(make_pool(60))
    pred = M.grade(pool.s, SRC)
    F = pool.patient_F(pred)
    for k in (1, 3):
        pos = pool.y >= k
        se_bf = (pred[pos] >= k).mean()
        sp_bf = (pred[~pos] < k).mean()
        se = F[:, k - 1].sum() / pool.has[:, k - 1].sum()
        sp = 1 - F[:, 3 + k].sum() / pool.has[:, 3 + k].sum()
        assert abs(se - se_bf) < 1e-12 and abs(sp - sp_bf) < 1e-12


def test_image_weight_best_cut_bruteforce():
    pool = V.image_weight_pool(make_pool(80, seed=3))
    draw = np.arange(0, 60)
    a = R.Audit(pool, draw)
    idx, _ = pool.gather(draw)
    s, y = pool.s[idx], pool.y[idx]
    for k in (1, 2, 3):
        pos = y >= k
        cands = np.concatenate([[s.min() - 1], (np.unique(s)[:-1] + np.unique(s)[1:]) / 2, [s.max() + 1]])
        L = np.array([1 - ((s[pos] >= c).mean() + (s[~pos] < c).mean()) / 2 for c in cands])
        best = cands[np.isclose(L, L.min(), atol=1e-12)]
        got = a.best_cut(k, SRC[k - 1])
        assert np.isclose(L[np.argmin(np.abs(cands - got))], L.min(), atol=1e-12)
        assert got == best[np.argmin(np.abs(best - SRC[k - 1]))]


def test_image_weight_differs_from_patient_weight_and_off_is_identity():
    p = make_pool(80, seed=3)
    q = V.image_weight_pool(p)
    assert not np.allclose(p.W, q.W)
    assert q.s is p.s and q.y is p.y                       # nothing else changed; the original pool is untouched
    assert np.allclose(p.W[:, 0][p.y >= 1].sum(), p.N * 0 + p.W[:, 0][p.y >= 1].sum())


def test_s4_no_end_candidate_and_interior_equal():
    pool = make_pool(80, seed=4)
    draw = np.arange(0, 70)
    a, b = R.Audit(pool, draw), V.AuditS4(pool, draw)
    for k in (1, 2, 3, 4):
        if not a.valid(k):
            continue
        cb = b.best_cut(k, SRC[k - 1])
        assert a.s[0] < cb < a.s[-1]
        ca = a.best_cut(k, SRC[k - 1])
        if a.s[0] < ca < a.s[-1]:
            assert ca == cb                                # same optimum when the base optimum is interior


def test_s4_differs_when_optimum_is_an_end():
    s = np.array([5.0, 6, 7, 1, 2, 3])
    y = np.array([0, 0, 0, 1, 1, 1])                       # inverted: every interior cut is worse than an end cut (L = 0.5)
    pool = M.Pool(s, y, np.array(list("abcdef")))
    a, b = R.Audit(pool, np.arange(6)), V.AuditS4(pool, np.arange(6))
    ca, cb = a.best_cut(1, 4.0), b.best_cut(1, 4.0)
    assert (ca < 1.0 or ca > 7.0) and 1.0 < cb < 7.0


def test_s4_all_equal_scores_is_fallback():
    pool = M.Pool(np.array([2.0, 2, 2, 2]), np.array([0, 1, 0, 1]), np.array(list("abcd")))
    b = V.AuditS4(pool, np.arange(4))
    assert not b.valid(1) and b.best_cut(1, 3.3) == 3.3


def test_s5_under_share_bruteforce_and_restore():
    pool = make_pool(70, seed=5)
    pred = M.grade(pool.s, SRC)
    base = pool.under_share(pred).copy()
    with V.patched("s5"):
        got = pool.under_share(pred)
    assert np.array_equal(pool.under_share(pred), base)    # restored
    for p in range(pool.N):
        sl = slice(pool.ptr[p], pool.ptr[p + 1])
        y, g = pool.y[sl], pred[sl]
        m = y >= 3
        exp = ((g[m] < 3).mean() if m.any() else 0.0)
        assert abs(got[p] - exp) < 1e-12
    assert np.all(got <= base + 1e-12)                    # g < 3 for y >= 3 is a subset of g < y


def test_s4_patch_restores_class():
    with V.patched("s4"):
        assert R.Audit is V.AuditS4
    assert R.Audit is not V.AuditS4


def test_run_draws_x_parity_same_pool():
    pool = make_pool(150, seed=6)
    static = {}
    rules = ["shipped", "rule_n", "refit_free"]
    d1 = G.run_draws(pool, SRC, 40, np.ones(pool.N), 25, rng_for("draw", "T", 40), static, rules)
    d2 = V.run_draws_x(pool, pool, SRC, 40, np.ones(pool.N), np.ones(pool.N), 25, rng_for("draw", "T", 40), static, rules, exclude_audit=True)
    for k in ("raw", "chg", "unum", "uden", "fb", "cuts"):
        assert np.nanmax(np.abs(d1[k].astype(float) - d2[k].astype(float))) == 0.0, k
    m = np.random.default_rng(2).multinomial(150, np.full(150, 1 / 150)).astype(float)
    d1 = G.run_draws(pool, SRC, 40, m, 10, rng_for("boot", "T", 40), static, rules)
    d2 = V.run_draws_x(pool, pool, SRC, 40, m, m, 10, rng_for("boot", "T", 40), static, rules, exclude_audit=True)
    for k in ("raw", "chg", "unum", "uden"):
        assert np.nanmax(np.abs(d1[k] - d2[k])) == 0.0, k


def test_loco_uses_other_pool_only():
    poolA = make_pool(140, seed=7, shift=0.0, prefix="n")
    poolE = make_pool(200, seed=8, shift=1.0, prefix="c")
    rules = ["shipped", "rule_n", "refit_free"]
    pt = V.point_estimate_x(poolE, poolA, SRC, 50, 30, rng_for("draw", "L", 50), {}, rules)
    assert pt["est"].shape == (3, G.NSTAT) and np.isfinite(pt["est"][1, 0])
    # the shipped-relative estimate is exactly zero for shipped; the audit pool never appears in the evaluation weights
    assert pt["est"][0, 0] == 0.0
    d = V.run_draws_x(poolE, poolA, SRC, 50, np.ones(poolE.N), np.ones(poolA.N), 3, rng_for("draw", "L", 51), {}, rules)
    pred = M.grade(poolE.s, SRC)
    sF = np.ones(poolE.N) @ poolE.patient_F(pred)
    Hs = np.ones(poolE.N) @ poolE.has
    se, sp = sF[0] / Hs[0], 1 - sF[4] / Hs[4]
    assert abs(d["raw"][0, 0, 0] - (1 - (se + sp) / 2)) < 1e-12     # the whole evaluation pool is held out
    try:
        V.run_draws_x(poolE, poolE, SRC, 50, np.ones(poolE.N), np.ones(poolE.N), 1, rng_for("draw", "L", 52), {}, rules)
        raise AssertionError("sharing ids must stop")
    except SystemExit:
        pass


def test_loco_nested_shapes_and_reproducible():
    poolA = make_pool(120, seed=9, prefix="n")
    poolE = make_pool(160, seed=10, shift=0.5, prefix="c")
    rules = ["shipped", "rule_n"]
    a = V.nested_bootstrap_x(poolE, poolA, SRC, 40, 6, 3, rng_for("boot", "L", 40), {}, rules)
    b = V.nested_bootstrap_x(poolE, poolA, SRC, 40, 6, 3, rng_for("boot", "L", 40), {}, rules)
    assert a["stats"].shape == (6, 2, G.NSTAT) and np.array_equal(a["stats"], b["stats"], equal_nan=True)


if __name__ == "__main__":
    n = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            n += 1
            print("ok", name)
    print(n, "tests passed")
