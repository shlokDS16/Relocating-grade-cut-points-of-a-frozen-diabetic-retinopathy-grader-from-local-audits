"""Constructed-data tests of the P3 pipeline (src/run, P3_CONTRACT C7). Run: python -m pytest tests/test_run_core.py -q"""
import inspect
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src", "run"))
sys.path.insert(0, os.path.join(ROOT, "analysis", "verify"))

import consts  # noqa: E402
import data as D  # noqa: E402
import design as G  # noqa: E402
import freeze as FZ  # noqa: E402
import metrics as M  # noqa: E402
import rules as R  # noqa: E402
import sim  # noqa: E402


# ---------------- metrics against hand values ----------------

def test_boundary_metrics_hand_values():
    pool = M.Pool([0.0, 2.0, 0.5, 1.5], [0, 1, 1, 0], ["p1", "p1", "p2", "p3"])
    pred = M.grade(pool.s, [1.0, 1e9, 1e9, 1e9])
    se, sp, L = M.boundary_metrics(pool, pred)
    assert se[0] == pytest.approx(0.5) and sp[0] == pytest.approx(0.5) and L[0] == pytest.approx(0.5)
    assert np.isnan(L[1:]).all()


def test_patient_weights_split_over_images():
    pool = M.Pool([2.0, 0.0, 2.0, -1.0], [1, 1, 1, 0], ["a", "a", "b", "c"])
    pred = M.grade(pool.s, [1.0, 1e9, 1e9, 1e9])
    se, sp, L = M.boundary_metrics(pool, pred)
    assert se[0] == pytest.approx((0.5 + 1.0) / 2) and sp[0] == pytest.approx(1.0)


def test_qwk_matches_direct_formula():
    rng = np.random.default_rng(1)
    y = rng.integers(0, 5, 300)
    p = np.clip(y + rng.integers(-1, 2, 300), 0, 4)
    O = np.zeros((5, 5))
    for a, b in zip(y, p):
        O[a, b] += 1
    w = np.array([[(i - j) ** 2 / 16 for j in range(5)] for i in range(5)])
    E = np.outer(O.sum(1), O.sum(0)) / O.sum()
    assert M.qwk(y, p) == pytest.approx(1 - (w * O).sum() / (w * E).sum())
    assert M.qwk(y, y) == pytest.approx(1.0)


def test_patient_level_grade_change_and_qwk():
    # patient a: grades [0,3] predicted [0,2] -> patient grade 3 -> 2; patient b: [1] predicted [1]
    pool = M.Pool([0.0, 3.0, 1.0], [0, 3, 1], ["a", "a", "b"])
    ref = np.array([0, 3, 1])
    pred = np.array([0, 2, 1])
    assert list(pool.patient_grade(pred)) == [2, 1] and list(pool.ymax) == [3, 1]
    assert (pool.patient_grade(pred) != pool.patient_grade(ref)).sum() == 1   # patient a changed (grade 3 -> 2); image-any would also say 1 here
    # two images moving inside one patient without changing the patient maximum is NOT a changed patient (C7.10)
    pool2 = M.Pool([0.0, 3.0], [0, 3], ["a", "a"])
    assert (pool2.patient_grade(np.array([1, 3])) == pool2.patient_grade(np.array([0, 3]))).all()


def test_under_share_is_image_share():
    pool = M.Pool([0, 0, 0, 0], [4, 3, 1, 4], ["a", "a", "a", "b"])
    pred = np.array([4, 2, 0, 1])
    u = pool.under_share(pred)           # patient a: images with ICDR >= 3 are 2 (grades 4, 3); one under-graded -> 0.5; patient b: 1 of 1
    assert u == pytest.approx([0.5, 1.0])


def test_small_cell_rule_and_routing():
    assert [M.small_cell(c) for c in (0, 1, 4, 5, 10, 11, 90)] == ["0", "S", "S", "S", "S", "11", "90"]   # OI-017: 1-10 -> S
    assert consts.C()["small_cell_threshold"] == M.SMALL_CELL_THR == 11
    out = M.suppress_cells({"g0": 80, "g1": 3, "g2": 12, "g3": 40}, total=135)
    assert out["g1"] == "S" and out["g2"] == "S"
    r = M.route_counts({"n_clusters": 3, "n_ge_k": {"3": 2, "4": 50}, "rate": 0.2, "est": 3})
    assert r["n_clusters"] == "S" and r["n_ge_k"] == {"3": "S", "4": "50"} and r["rate"] == 0.2 and r["est"] == 3  # est is not a count key


def test_a11_writer_refuses_identifier_columns(tmp_path):
    with pytest.raises(SystemExit):
        M.safe_to_csv(pd.DataFrame({"patient_id": ["x"], "v": [1]}), tmp_path / "x.csv")
    out = M.safe_to_csv(pd.DataFrame({"n_patients": [3, 40], "est": [0.1, 0.2]}), tmp_path / "ok.csv", count_cols=["n_patients"])
    assert list(out.n_patients) == ["S", "40"]


# ---------------- rules ----------------

def test_pava_and_clip():
    assert np.allclose(R.pava([3, 1, 2]), [2, 2, 2])
    assert np.allclose(R.clip_monotone([3, 1, 2, 5]), [3, 3, 3, 5])      # t1 never moved


def test_rules_monotone_t1_unmoved_and_carry():
    rng = np.random.default_rng(3)
    pool = sim.make_pool(rng, 600, sim.PREV_BRSET, off=[2, 2, 0, 0, 0])
    static = dict(em_offset=sim.SRC + 0.5, qmatch=sim.SRC + 0.2)
    for _ in range(60):
        drawn = rng.choice(pool.N, 50, replace=False)
        aud = R.Audit(pool, drawn)
        cuts = R.all_rules(pool, drawn, sim.SRC, static)
        for r, c in cuts.items():
            if r.startswith("_"):
                continue
            assert np.all(np.diff(c) >= -1e-12), (r, c)
        assert "accept_gated" not in cuts
        assert cuts["rule_n"][0] == aud.best_cut(1, sim.SRC[0]) and cuts["refit_free"][0] == cuts["rule_n"][0]   # t1 never moved by clipping
        c = cuts["rule_n"]
        assert c[2] - c[1] == pytest.approx(sim.SRC[2] - sim.SRC[1]) and c[3] - c[2] == pytest.approx(sim.SRC[3] - sim.SRC[2])
        t = cuts["rule_t1"]
        assert t[0] == c[0] and np.all(t[1:] >= sim.SRC[1:] - 1e-12)


def _population_cut(rng, off, k, prev):
    big = sim.make_pool(rng, 40000, prev, off=off)
    return R.Audit(big, np.arange(big.N)).best_cut(k, sim.SRC[k - 1])


def test_rule_n_recovers_known_shift_at_boundary_1():
    prev = np.array([0.5, 0.15, 0.15, 0.1, 0.1])
    off = np.array([2.0, 0, 0, 0, 0])
    rng = np.random.default_rng(11)
    truth = _population_cut(rng, off, 1, prev)
    assert truth > sim.SRC[0] + 0.5
    est = [R.rule_n(R.Audit(p, np.arange(p.N)), sim.SRC)[0] for p in (sim.make_pool(rng, 400, prev, off=off) for _ in range(40))]
    assert abs(np.mean(est) - truth) < 0.35
    est0 = [R.rule_n(R.Audit(p, np.arange(p.N)), sim.SRC)[0] for p in (sim.make_pool(rng, 400, prev) for _ in range(30))]
    assert abs(np.mean(est0) - sim.SRC[0]) < 0.35


def test_offset_and_affine_recover_pure_translation():
    rng = np.random.default_rng(5)
    pool = sim.make_pool(rng, 800, np.array([0.4, 0.15, 0.15, 0.15, 0.15]), off=np.full(5, 2.0))
    aud = R.Audit(pool, np.arange(pool.N))
    assert np.allclose(R.offset1(aud, sim.SRC), sim.SRC + 2.0, atol=0.6)
    assert np.allclose(R.affine(aud, sim.SRC), sim.SRC + 2.0, atol=0.8)


def test_majority_constant_grade():
    pool = M.Pool([0, 1, 2, 3], [0, 0, 0, 3], ["a", "b", "c", "d"])
    assert (M.grade(pool.s, R.majority(R.Audit(pool, np.arange(4)))) == 0).all()


def test_em_recovers_label_shift_and_identity():
    rng = np.random.default_rng(7)
    t = np.array([-0.5, 1.0, 3.0, 4.5])
    s = rng.normal(1.5, 3.0, 400000)
    P = R.coral_probs(s, t)
    pi_src = P.mean(0)
    pi_t = np.array([0.55, 0.15, 0.15, 0.08, 0.07])
    w = (P * (pi_t / pi_src)[None, :]).sum(1)
    keep = rng.choice(len(s), 150000, p=w / w.sum())
    assert np.abs(R.em_prior(s[keep], t, pi_src) - pi_t).max() < 0.012
    cuts, pi_same = R.em_offset(s[:150000], t, pi_src)
    assert np.allclose(cuts, t, atol=0.05) and np.abs(pi_same - pi_src).max() < 0.01
    q = R.qmatch(s[keep], pi_t)
    assert np.allclose([(s[keep] >= c).mean() for c in q], [pi_t[k:].sum() for k in (1, 2, 3, 4)], atol=0.01)


def test_a7_label_free_rules_take_no_labels():
    for fn in (R.static_rules, R.em_offset, R.qmatch, R.em_prior):
        names = set(inspect.signature(fn).parameters)
        assert names <= {"s", "t", "pi_src", "pi_t"}, (fn.__name__, names)
    rng = np.random.default_rng(2)
    s = rng.normal(1, 2, 3000)
    t = np.array([-0.5, 1.0, 3.0, 4.5])
    pi = np.array([0.4, 0.2, 0.2, 0.1, 0.1])
    a = R.static_rules(s, t, pi)
    # labels cannot reach it; the same call after shuffling a stand-in label array gives identical output
    _ = rng.permutation(rng.integers(0, 5, 3000))
    b = R.static_rules(s, t, pi)
    assert np.array_equal(a["em_offset"], b["em_offset"]) and np.array_equal(a["qmatch"], b["qmatch"])


# ---------------- design: nested ID-disjoint bootstrap, H1, H2, gates ----------------

def _small_world(seed=21, N=300):
    rng = np.random.default_rng(seed)
    pool = sim.make_pool(rng, N, np.array([0.5, 0.15, 0.15, 0.1, 0.1]), off=[2.5, 2.0, 0, 0, 0])
    return rng, pool, dict(em_offset=sim.SRC + 0.5, qmatch=sim.SRC + 0.2)


def test_run_draws_audit_and_heldout_disjoint_with_multiplicities():
    rng, pool, static = _small_world()
    m = rng.multinomial(pool.N, np.full(pool.N, 1.0 / pool.N)).astype(float)
    assert (m == 0).any() and (m > 1).any()
    d = G.run_draws(pool, sim.SRC, 50, m, 8, rng, static)         # A3 inside raises SystemExit if violated
    assert d["raw"].shape == (8, len(R.RULES), 13) and (d["uden"] > 0).all()
    # hand check of a draw: audit clusters carry no weight, so the shipped held-out L equals the weighted ratio over the others
    rng2 = np.random.default_rng(5)
    audit = rng2.choice(np.flatnonzero(m > 0), 50, replace=False)
    w = m.copy()
    w[audit] = 0
    F = pool.patient_F(M.grade(pool.s, sim.SRC))
    se, sp, L = M.L_from_F(F * w[:, None], pool.has * w[:, None])
    assert np.isfinite(L[0]) and w[audit].sum() == 0


def test_a3_fires_if_budget_exceeds_support():
    rng, pool, static = _small_world(N=60)
    m = np.zeros(pool.N)
    m[:30] = 1
    with pytest.raises(ValueError):
        G.run_draws(pool, sim.SRC, 40, m, 2, rng, static)


def test_point_and_nested_agree_and_detect_shift():
    rng, pool, static = _small_world()
    pt = G.point_estimate(pool, sim.SRC, 60, 60, rng, static)
    nb = G.nested_bootstrap(pool, sim.SRC, 60, 40, 4, rng, static)
    i = pt["rules"].index("rule_n")
    assert pt["est"][0, :].tolist() == [0.0] * 4 + [0.0] * 8 + [0.0, 0.0, 0.0, 0.0]   # shipped vs itself
    assert pt["est"][i, 0] < -0.05 and abs(nb["stats"][:, i, 0].mean() - pt["est"][i, 0]) < 0.08
    assert G.p_two_sided(nb["stats"][:, i, 0]) < 0.06
    rows = G.result_rows("T", 60, pt, nb, {3: "powered", 4: "powered"})
    qs = {r["quantity"] for r in rows}
    assert not ({"dL2", "dSe2", "dSp2"} & qs) and {"cut_t2", "chg01", "chg_any", "dL3", "dL4"} <= qs   # 1|2: cut value only
    assert [r for r in rows if r.get("p_two") is not None and r["quantity"] == "dL1" and r["rule"] == "rule_n"]
    assert not [r for r in rows if "p_two" in r and (r["rule"] != "rule_n" or r["quantity"] != "dL1")]


def test_two_sided_p_and_holm_and_paper_rule():
    assert G.p_two_sided(np.full(999, -1.0)) < 0.01 and G.p_two_sided(np.r_[np.full(500, -1.0), np.full(500, 1.0)]) > 0.9
    assert list(G.holm([0.001, 0.2, 0.004, 0.03], 0.05)) == [True, False, True, False]
    st = ["BRSET-Canon", "BRSET-Nikon", "mBRSET", "DeepDRiD"]
    ok = dict.fromkeys(st, True)
    delta = dict.fromkeys(st, -0.05)
    dec, passed = G.h1_decide(dict(zip(st, [0.001, 0.002, 0.003, 0.5])), delta, ok)
    assert dec["mBRSET"] == "beneficial" and passed
    dec, passed = G.h1_decide(dict(zip(st, [0.001, 0.002, 0.4, 0.5])), delta, ok)
    assert not passed                                   # only the two BRSET strata: no pass (C7.2)
    dec, passed = G.h1_decide(dict(zip(st, [0.001, 0.002, 0.003, 0.5])), dict(delta, mBRSET=+0.05), ok)
    assert dec["mBRSET"] == "harm" and not passed       # rejection with G < 0 is a confirmed harm, not a pass
    ok2 = dict(ok, mBRSET=False)                        # gate failure: stays in the family at p = 1, never rejected
    dec, passed = G.h1_decide(dict(zip(st, [0.001, 0.002, 0.003, 0.004])), delta, ok2)
    assert dec["mBRSET"] == "not rejected" and dec["DeepDRiD"] == "beneficial" and passed


def test_h2_paired_mean_difference():
    rng, pool, static = _small_world(N=400)
    pts, nbs = {}, {}
    for cam in ("c1", "c2"):
        pts[cam] = G.point_estimate(pool, sim.SRC, 60, 40, rng, static)
        nbs[cam] = G.nested_bootstrap(pool, sim.SRC, 60, 30, 4, rng, static)
    r = G.h2_estimate(pts, nbs, "refit_free", "rule_n")
    assert np.isfinite(r["est"]) and r["lo"] <= r["hi"] and r["B"] == 30
    assert "p" not in r and "severe_count_ok" not in r          # PREREG v0.6 (CF-H2): descriptive estimate and interval, no p-value, no gate flag
    same = G.h2_estimate(pts, nbs, "rule_n", "rule_n")
    assert same["est"] == 0.0 and same["lo"] == 0.0 and same["hi"] == 0.0


def test_gates():
    assert G.gate_a(98, 100) and not G.gate_a(97, 100)
    pool = M.Pool(np.zeros(60), np.r_[np.full(49, 3), np.full(11, 0)], [str(i) for i in range(60)])
    assert G.gate_b(pool, 3) == ("not powered", 49) and G.gate_b(M.Pool(np.zeros(50), np.full(50, 4), [str(i) for i in range(50)]), 4)[0] == "powered"
    fb = np.zeros((100, 4), bool)
    fb[:4, 0] = True
    assert G.gate_e(fb) == (True, 0.04)
    fb[:, 1:] = True                                   # fallbacks at 1|2, 2|3, 3|4 are counted, never gated (D0014)
    assert G.gate_e(fb) == (True, 0.04)
    fb[:5, 0] = True
    assert G.gate_e(fb)[0] is False
    assert not hasattr(G, "gate_c")                      # gate (c) dropped (C7.8)


def test_no_accept_gated_anywhere():
    assert "accept_gated" not in R.RULES and not hasattr(R, "accept_flags") and not hasattr(R, "accept_gated")
    assert "with_accept" not in inspect.signature(G.run_draws).parameters


def test_seeds_keyed_and_order_independent():
    a = consts.rng_for("draw", "mBRSET", 100).random(3)
    consts.rng_for("draw", "DeepDRiD", 50).random(3)
    b = consts.rng_for("draw", "mBRSET", 100).random(3)
    assert np.array_equal(a, b)
    assert not np.array_equal(a, consts.rng_for("boot", "mBRSET", 100).random(3))
    assert not np.array_equal(a, consts.rng_for("draw", "mBRSET", 50).random(3))


def test_constants_frozen_file():
    c = consts.C()
    assert (c["R_point"], c["B"], c["R_in"], c["primary_n"], c["alpha"]) == (1000, 1000, 10, 100, 0.05)
    assert c["strata"] == ["BRSET-Canon", "BRSET-Nikon", "mBRSET", "DeepDRiD"] and c["gate_b_boundaries"] == [3, 4]


# ---------------- data layer: dev slice, clusters, A5, A6 ----------------

def _find_pid(dataset, want_dev, start=0):
    i = start
    while True:
        if D.dev_flag(dataset, f"x{i}") == want_dev:
            return f"x{i}"
        i += 1


def _frame(rows):
    return pd.DataFrame(rows, columns=["dataset", "patient_id", "camera", "icdr_grade", "score"])


def test_dev_slice_assertion_stops_the_run():
    dev_pid, ok_pid = _find_pid("brset", True), _find_pid("brset", False)
    assert D.assert_no_dev(pd.DataFrame({"dataset": ["brset"], "patient_id": [ok_pid]}))
    with pytest.raises(SystemExit):
        D.assert_no_dev(pd.DataFrame({"dataset": ["brset"] * 2, "patient_id": [ok_pid, dev_pid]}))
    fr = pd.DataFrame({"dataset": ["brset"] * 2, "patient_id": [ok_pid, dev_pid], "stratum": ["BRSET-Canon"] * 2, "cluster": ["a", "b"],
                       "score": [0.1, 0.2], "icdr_grade": [0, 1], "dev": [False, True]})
    with pytest.raises(SystemExit):
        D.pools_from(fr, strata=["BRSET-Canon"])
    with pytest.raises(SystemExit):
        D.pools_from(fr, strata=["BRSET-Canon"], kind="dev")


def test_clusters_dev_rule_and_majority_camera():
    d1, d2 = _find_pid("brset", True), _find_pid("brset", True, start=500)
    n1, n2, n3 = _find_pid("brset", False), _find_pid("brset", False, start=500), _find_pid("brset", False, start=1000)
    rows = []
    for pid in (d1, d2, n1, n2, n3):
        rows += [("brset", pid, "Canon CR", 0, 0.0), ("brset", pid, "Canon CR", 1, 1.0)]
    rows += [("brset", n3, "NIKON NF5050", 0, 0.0)] * 3                      # n3 has 3 Nikon images against 2 Canon: Nikon patient
    d = _frame(rows)
    pairs = [(f"brset|{d1}", f"brset|{n1}"), (f"brset|{n2}", f"brset|{n3}"), (f"brset|{n2}", "brset|not_in_data")]
    d, cnt = D.assign_strata(d, pairs)
    assert cnt["n_multi_patient_clusters"] == 2 and cnt["n_pairs_applied"] == 2
    conf, dev, sc = D.split_dev(d)
    assert set(conf.patient_id) == {n2, n3} and set(dev.patient_id) == {d2}          # cluster (d1, n1) is mixed: dropped from both
    assert sc["n_mixed_clusters_dropped"] == 1 and sc["n_nondev_patients_dropped"] == 1
    assert conf.cluster.nunique() == 1                                                # twins n2, n3 are one unit
    assert set(conf.stratum) == {"BRSET-Canon"}                                       # cluster majority: 4 Canon vs 3 Nikon images
    pools = D.pools_from(conf)
    assert pools["BRSET-Canon"].N == 1


def test_dual_camera_patient_majority_ties_canon_and_counted():
    p = _find_pid("brset", False)
    q = _find_pid("brset", False, start=700)
    d = _frame([("brset", p, "Canon CR", 0, 0.0), ("brset", p, "NIKON NF5050", 0, 0.0), ("brset", q, "NIKON NF5050", 1, 1.0)])
    d, cnt = D.assign_strata(d, [])
    assert cnt["n_brset_patients_both_cameras"] == 1
    assert d[d.patient_id == p].stratum.unique().tolist() == ["BRSET-Canon"] and d[d.patient_id == q].stratum.unique().tolist() == ["BRSET-Nikon"]


def test_a5_allow_list_and_no_scheme_column():
    assert D.assert_columns(consts.C()["allowed_columns"])
    for bad in (["dataset", "DR_SDRG"], ["dataset", "grade_native"], ["dataset", "camera", "laser_treated"]):
        with pytest.raises(SystemExit):
            D.assert_columns(bad)


def test_a6_frozen_cuts_equal_run_table_and_fail_when_changed(tmp_path):
    cuts, prior = D.source_info()
    assert cuts.shape == (4,) and np.all(np.diff(cuts) >= 0) and prior.sum() == pytest.approx(1.0, abs=1e-6)
    f = pd.read_csv(D.FROZEN_CUTS)
    f.loc[f.name == "t2", "value"] += 0.01
    f.to_csv(tmp_path / "bad.csv", index=False)
    with pytest.raises(SystemExit):
        D.source_info(path=tmp_path / "bad.csv")


# ---------------- freeze ----------------

def test_check_manifest(tmp_path):
    (tmp_path / "research").mkdir()
    f = tmp_path / "research" / "PREREG.md"
    f.write_text("frozen", encoding="utf-8")
    mf = tmp_path / "m.json"
    with pytest.raises(SystemExit):
        FZ.check_manifest(tmp_path, mf, ["research/PREREG.md"])
    mf.write_text(json.dumps({"files": {"research/PREREG.md": FZ.md5_of(f)}}), encoding="utf-8")
    assert FZ.check_manifest(tmp_path, mf, ["research/PREREG.md"])["files"]
    with pytest.raises(SystemExit):
        FZ.check_manifest(tmp_path, mf, ["research/PREREG.md", "research/POWER.md"])
    (tmp_path / "research" / "POWER.md").write_text("x", encoding="utf-8")
    with pytest.raises(SystemExit):
        FZ.check_manifest(tmp_path, mf, ["research/*.md"])
    f.write_text("changed", encoding="utf-8")
    with pytest.raises(SystemExit):
        FZ.check_manifest(tmp_path, mf, ["research/PREREG.md"])


def test_required_globs_follow_c7_10():
    need = {"research/PREREG.md", "research/POWER.md", "research/CLAIM_TYPES.md", "research/EXPERIMENT_PLAN.md", "src/run/*.py",
            "src/run/design_constants.json", "tests/*.py", "analysis/verify/*.py", "results/frozen/*.csv"}
    assert need <= set(FZ.REQUIRED_GLOBS)
    man = FZ.build_manifest()
    assert "src/run/design_constants.json" in man["files"] and "results/frozen/source_cuts.csv" in man["files"] and "tests/test_run_core.py" in man["files"]


@pytest.mark.skipif(os.path.exists(os.path.join(ROOT, "research", "FREEZE_MANIFEST.json")), reason="freeze recorded: the entry point would run on real data")
def test_run_confirm_refuses_now():
    r = subprocess.run([sys.executable, os.path.join(ROOT, "src", "run", "run_confirm.py"), "--out", os.path.join(ROOT, "runs", "_none")],
                       capture_output=True, text=True, timeout=60)
    assert r.returncode != 0 and "FREEZE REFUSED" in r.stderr
    assert not os.path.exists(os.path.join(ROOT, "runs", "_none"))
    src = open(os.path.join(ROOT, "src", "run", "run_confirm.py")).read().splitlines()
    assert src[0].startswith("from freeze import check_manifest") and src[1].startswith("check_manifest(")


def test_nested_redraws_thin_resamples_and_reports_count():
    rng, pool, static = _small_world(N=130)
    nb = G.nested_bootstrap(pool, sim.SRC, 70, 6, 2, rng, static, ["shipped", "rule_n"])   # needs >= 90 distinct of ~82 expected: many redraws
    assert nb["redraws"] >= 0 and nb["stats"].shape == (6, 2, G.NSTAT)


def test_em_cut_is_a_grid_point_and_majority_is_image_count():
    s = np.random.default_rng(0).normal(1, 2, 2000)
    t = np.array([-0.5, 1.0, 3.0, 4.5])
    cuts, _ = R.em_offset(s, t, np.array([0.4, 0.2, 0.2, 0.1, 0.1]))
    g = np.linspace(s.min() - 3, s.max() + 3, 4001)
    assert all(np.isclose(g, c).any() for c in cuts)
    pool = M.Pool([0, 0, 0, 0, 0], [0, 1, 1, 1, 0], ["a", "b", "b", "b", "c"])     # image counts: grade 1 has 3 images, grade 0 has 2
    assert (M.grade(pool.s, R.majority(R.Audit(pool, np.arange(3)))) == 1).all()


def test_contrast_rows_present():
    rng, pool, static = _small_world(N=300)
    rules = ["shipped", "rule_n", "rule_t1", "refit_free"]
    pt = G.point_estimate(pool, sim.SRC, 60, 20, rng, static, rules)
    nb = G.nested_bootstrap(pool, sim.SRC, 60, 12, 3, rng, static, rules)
    rows = G.result_rows("T", 60, pt, nb)
    lab = {(r["rule"], r["quantity"]) for r in rows}
    assert ("rule_t1_minus_rule_n", "dL1") in lab and ("refit_free_minus_rule_n", "dSe3") in lab and ("refit_free_minus_rule_n", "dSe4") in lab
    r1 = [r for r in rows if r["rule"] == "rule_t1_minus_rule_n" and r["quantity"] == "dL1"][0]
    assert abs(r1["est"]) < 1e-9                 # same t1 in both rules: identical H1 estimate


def test_a9_pool_counts_assertion(tmp_path):
    rows = []
    for i in range(6):
        rows += [("mbrset", f"p{i}", "portable", 3 if i < 2 else 0, 0.5)] * 2
    d = _frame(rows)
    d["cluster"] = d.dataset + "|" + d.patient_id
    d["stratum"] = "mBRSET"
    conf = d
    cnt = D.pool_counts_frame(conf).set_index("stratum")
    assert cnt.loc["mBRSET", "clusters"] == 6 and cnt.loc["mBRSET", "clusters_ge3"] == 2 and cnt.loc["mBRSET", "images"] == 12
    f = tmp_path / "pool_counts.csv"
    D.write_pool_counts(conf, f)
    ref = pd.read_csv(f, dtype=str).set_index("stratum")
    assert ref.loc["mBRSET", "clusters"] == "S" and ref.loc["mBRSET", "clusters_ge3"] == "S"      # 6 and 2 are small cells under OI-017 (1-10)
    assert D.assert_pool_counts(conf, f)
    bad = conf.copy()
    bad.loc[bad.patient_id == "p5", "stratum"] = "DeepDRiD"
    with pytest.raises(SystemExit):
        D.assert_pool_counts(bad, f)
    with pytest.raises(SystemExit):
        D.assert_pool_counts(conf, tmp_path / "missing.csv")


def test_cf1_dropped_draw_counts_per_boundary():
    rng = np.random.default_rng(4)
    st = dict(em_offset=sim.SRC, qmatch=sim.SRC)
    pool = sim.make_pool(rng, 40, np.array([0.85, 0.05, 0.04, 0.03, 0.03]))
    pt = G.point_estimate(pool, sim.SRC, 20, 200, rng, st, ["shipped", "rule_n"])
    d = pt["n_dropped_empty_class"]
    assert d.shape == (4,) and (d >= 0).all() and (d <= 200).all()
    assert (d == np.isnan(pt["raw"]["raw"][:, 0, 0:4]).sum(0)).all()                 # equals a hand count of undefined held-out L_k
    # certain case: no cluster has a grade 4 image, so every draw lacks the boundary-4 positive class and none lacks boundary 1
    pool2 = M.Pool(np.arange(200, dtype=float), np.r_[np.zeros(100, int), np.full(100, 2)], [str(i) for i in range(200)])
    pt2 = G.point_estimate(pool2, sim.SRC, 10, 50, rng, st, ["shipped", "rule_n"])
    assert pt2["n_dropped_empty_class"].tolist() == [0, 0, 50, 50]
    nb = G.nested_bootstrap(pool2, sim.SRC, 10, 5, 3, rng, st, ["shipped", "rule_n"])
    assert nb["n_dropped_empty_class"].tolist() == [0, 0, 15, 15]


def test_cf1_h2_empty_S_counts_and_small_cell_routing():
    rng = np.random.default_rng(6)
    pool = M.Pool(np.arange(120, dtype=float), np.r_[np.zeros(90, int), np.full(30, 1)], [str(i) for i in range(120)])   # no severe cluster
    st = dict(em_offset=sim.SRC, qmatch=sim.SRC)
    rl = ["shipped", "rule_n", "refit_free"]
    pt = {"c": G.point_estimate(pool, sim.SRC, 10, 20, rng, st, rl)}
    nb = {"c": G.nested_bootstrap(pool, sim.SRC, 10, 6, 4, rng, st, rl)}
    assert pt["c"]["n_empty_S"] == 20
    r = G.h2_estimate(pt, nb)
    assert r["n_empty_S_point"] == 20 and r["n_empty_S_nested"] == 24
    routed = M.route_counts(dict(n_empty_S_point=3, n_dropped_empty_class_point=[0, 2, 7, 12], n_empty_S_nested=40))
    assert routed == dict(n_empty_S_point="S", n_dropped_empty_class_point=["0", "S", "S", "12"], n_empty_S_nested="40")


# ---------------- round 4: m3 branch row, m4 severe count, m5 A4, m6 derivable differences, m7 input hashes ----------------

def _dec(**kw):
    base = {"BRSET-Canon": "not rejected", "BRSET-Nikon": "not rejected", "mBRSET": "not rejected", "DeepDRiD": "not rejected"}
    base.update(kw)
    return base


def test_m3_branch_row_by_code():
    ben, harm = "beneficial", "harm"
    cases = [  # PREREG 13b v0.6: B3 and B4 are retired; H2 has no outcome state
        (_dec(**{"BRSET-Canon": ben, "BRSET-Nikon": ben, "mBRSET": ben}), True, "B1", 3, 0),
        (_dec(**{"BRSET-Canon": ben, "BRSET-Nikon": ben, "DeepDRiD": ben}), True, "B1", 3, 0),
        (_dec(**{"BRSET-Canon": ben, "BRSET-Nikon": ben, "mBRSET": ben, "DeepDRiD": harm}), True, "B2", 3, 1),
        (_dec(**{"BRSET-Canon": ben, "BRSET-Nikon": ben}), False, "B5a", 2, 0),
        (_dec(**{"BRSET-Canon": ben, "mBRSET": ben}), False, "B5b", 2, 0),
        (_dec(), False, "B5b", 0, 0),
        (_dec(**{"BRSET-Canon": ben, "mBRSET": harm}), False, "B6", 1, 1),
        (_dec(**{"BRSET-Canon": harm, "mBRSET": harm}), False, "B7", 0, 2),
    ]
    for dec, passed, b, nb_, nh in cases:
        r = G.branch_row(dec, passed)
        assert r == dict(branch=b, N_b=nb_, N_h=nh), (b, r)
    assert not hasattr(G, "h2_label")                     # no H2 test state exists
    with pytest.raises(TypeError):
        G.branch_row(_dec(), False, "positive")           # the H2 label is no longer an input


def test_m4_h2_reports_mean_severe_count_without_test_state():
    rng, pool, static = _small_world(N=300)
    rl = ["shipped", "rule_n", "refit_free"]
    pt = {"c": G.point_estimate(pool, sim.SRC, 60, 20, rng, static, rl)}
    nb = {"c": G.nested_bootstrap(pool, sim.SRC, 60, 6, 3, rng, static, rl)}
    h = G.h2_estimate(pt, nb)
    assert h["mean_severe_heldout_per_draw"] == pytest.approx(float(np.mean(pt["c"]["raw"]["uden"])))
    assert set(h) == {"est", "mc_se", "lo", "hi", "B", "n_empty_S_point", "n_empty_S_nested", "mean_severe_heldout_per_draw"}
    src = open(os.path.join(ROOT, "src", "run", "run_confirm.py")).read()
    assert "h2_label" not in src and "p_two_sided(" in src and src.count("h2_estimate") == 1   # H2 is always estimated; the only p-values are H1's


def test_m5_a4_one_stratum_per_cluster_and_patient():
    ok = _find_pid("brset", False)
    d = _frame([("brset", ok, "Canon CR", 0, 0.0), ("brset", ok, "Canon CR", 1, 1.0)])
    d, _ = D.assign_strata(d, [])
    assert D.assert_one_stratum(d)
    bad = d.copy()
    bad.loc[bad.index[0], "stratum"] = "BRSET-Nikon"
    with pytest.raises(SystemExit):
        D.assert_one_stratum(bad)
    bad2 = d.copy()
    bad2["stratum"] = ""
    with pytest.raises(SystemExit):
        D.assert_one_stratum(bad2)


def test_m6_totals_parts_and_differences_are_routed(tmp_path):
    assert M.route_pairs(100, {"scored": 97, "unscored": 3}) == {"scored": "S", "unscored": "S"}      # 3 hidden, so 97 is hidden too
    assert M.route_pairs(100, {"scored": 100, "unscored": 0}) == {"scored": "100", "unscored": "0"}
    assert M.route_pairs(100, {"scored": 60, "unscored": 40}) == {"scored": "60", "unscored": "40"}
    rows = []
    for i in range(20):                                                                                   # OI-017: sizes above the 1-10 band
        rows += [("brset", f"p{i}", "Canon CR", 4 if i < 15 else 3, 0.5 if i != 19 else np.nan)] * 2
    d = _frame(rows)
    d["cluster"] = d.dataset + "|" + d.patient_id
    d["stratum"] = "BRSET-Canon"
    f = tmp_path / "pc.csv"
    D.write_pool_counts(d, f)
    ref = pd.read_csv(f, dtype=str).set_index("stratum").loc["BRSET-Canon"]
    assert ref.clusters == "20" and ref.scored_clusters == "S" and ref.unscored_clusters == "S"         # 1 unscored cluster is a small cell; 19 would give it away by difference
    assert ref.clusters_ge3 == "20"
    d2 = d.copy()
    d2["score"] = 0.5
    D.write_pool_counts(d2, f)
    ref = pd.read_csv(f, dtype=str).set_index("stratum").loc["BRSET-Canon"]
    assert ref.scored_clusters == "20" and ref.unscored_clusters == "0"
    # ge4 (15 clusters) and ge3-not-4 (5 clusters): the 5 is S and the other part is hidden as well
    d3 = d2.iloc[:2].copy()                                                                               # one cluster: total 1 is S
    D.write_pool_counts(d3, f)
    assert pd.read_csv(f, dtype=str).set_index("stratum").loc["BRSET-Canon"].clusters == "S"
    D.write_pool_counts(d2, f)
    ref = pd.read_csv(f, dtype=str).set_index("stratum").loc["BRSET-Canon"]
    assert ref.clusters_ge4 == "S" and ref.clusters_ge3_not4 == "S"


def test_m7_input_hashes_written_from_bytes_and_asserted(tmp_path):
    sb = tmp_path / "sb"
    (sb / "runs").mkdir(parents=True)
    (sb / "runs" / "a.csv").write_text("x,y\n1,2\n")
    (sb / "b.bin").write_bytes(b"\x00\x01\x02")
    csv = tmp_path / "inputs.csv"
    h = D.write_inputs_hashes(csv, sb, ["runs/a.csv", "b.bin"])
    assert set(h) == {"runs/a.csv", "b.bin"} and all(len(v) == 64 for v in h.values())
    assert D.assert_inputs_hashes(csv, sb)
    (sb / "b.bin").write_bytes(b"\x00\x01\x03")
    with pytest.raises(SystemExit):
        D.assert_inputs_hashes(csv, sb)
    with pytest.raises(SystemExit):
        D.assert_inputs_hashes(tmp_path / "missing.csv", sb)
    assert "results/frozen/inputs_sha256.csv" in FZ.REQUIRED_GLOBS
    assert "assert_inputs_hashes" in inspect.getsource(D.load_d2).split("cols =")[0]      # asserted at load, before any parquet is read


# ---------------- OI-017 reader-side recovery check (FR-A-S07 relay, 2026-11-25) ----------------

def test_oi017_recovery_checker_flags_a_pinned_cell():
    leak = dict(stratum="mBRSET", clusters="12", images="40", scored_clusters="S", unscored_clusters="11",
                clusters_ge3="0", clusters_ge4="0", clusters_ge3_not4="0")
    assert D.recoverable_cells(leak, M.SMALL_CELL_THR) == ["scored_clusters"]       # 12 - 11 pins the hidden cell
    ok = dict(leak, unscored_clusters="S")
    assert D.recoverable_cells(ok, M.SMALL_CELL_THR) == []


def test_oi017_property_no_hidden_pool_cell_is_recoverable():
    rng = np.random.default_rng(17)
    for _ in range(3000):
        C = int(rng.choice([rng.integers(0, 25), rng.integers(0, 400)]))
        s = int(rng.integers(0, C + 1)) if rng.random() < 0.5 else C - int(rng.integers(0, min(C, 12) + 1))
        G = int(rng.integers(0, C + 1)) if rng.random() < 0.5 else int(rng.integers(0, min(C, 25) + 1))
        g4 = int(rng.integers(0, G + 1))
        r = dict(stratum=str(rng.choice(["BRSET-Canon", "BRSET-Nikon", "mBRSET"])), clusters=C, images=C + int(rng.integers(0, 3 * C + 1)),
                 scored_clusters=s, unscored_clusters=C - s, clusters_ge3=G, clusters_ge4=g4, clusters_ge3_not4=G - g4)
        out = D.route_pool_row(r)                                                        # raises SystemExit if a hidden cell is pinned
        shown = [int(v) for k, v in out.items() if k != "stratum" and v != "S"]
        assert all(v == 0 or v >= M.SMALL_CELL_THR for v in shown)
