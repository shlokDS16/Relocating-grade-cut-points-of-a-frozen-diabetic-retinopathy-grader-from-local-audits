"""Synthetic test of write_ledger.py (scratch folder only; nothing here is real data). Run: python analysis/ledger/test_write_ledger.py"""
import json
import sys
import tempfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import write_ledger as W  # noqa: E402

STRATA = ["BRSET-Canon", "BRSET-Nikon", "mBRSET", "DeepDRiD"]
P = {"BRSET-Canon": 0.001, "BRSET-Nikon": 0.004, "mBRSET": 0.02, "DeepDRiD": 0.2}


def make_run(d, label=None, run_id=None, p=P, dec=None):
    d.mkdir(parents=True)
    rows = []
    for s in STRATA:
        for n in (25, 50, 100, 200):
            rows.append(dict(stratum=s, n=n, rule="shipped", quantity="L_shipped_1", est=0.3))
            for q, est in (("dL1", -0.05), ("dL3", 0.01), ("dSe3", 0.0), ("chg01", 12.5), ("dQWK", 0.01), ("cut_t1", 2.5)):
                r = dict(stratum=s, n=n, rule="rule_n", quantity=q, est=est, mc_se=0.001, lo=est - 0.02, hi=est + 0.02, lo90=est - 0.01, hi90=est + 0.01)
                if q == "dL1" and n == 100:
                    r["p_two"] = p[s]
                if q == "dL3":
                    r["gate_b"] = "powered"
                rows.append(r)
            rows.append(dict(stratum=s, n=n, rule="refit_free", quantity="dL1", est=-0.06, mc_se=0.001, lo=-0.08, hi=-0.04))
            rows.append(dict(stratum=s, n=n, rule="rule_t1", quantity="dL1", est=-0.05, mc_se=0.001, lo=-0.07, hi=-0.03))
    pd.DataFrame(rows).to_csv(d / "results.csv", index=False)
    dec = dec or {"BRSET-Canon": "beneficial", "BRSET-Nikon": "beneficial", "mBRSET": "beneficial", "DeepDRiD": "not rejected"}
    h = dict(h1_p_two_sided=p, h1_delta_L01={s: -0.05 for s in STRATA}, h1_gate_ok={s: True for s in STRATA}, h1_decision=dec, h1_paper_pass=True,
             h2=dict(est=0.06, mc_se=0.001, lo=-0.1, hi=0.2, B=1000, n_empty_S_point=0, n_empty_S_nested=0, mean_severe_heldout_per_draw=55.0), branch="B1", N_b=3, N_h=0)
    gates = {s: dict(gate_a=True, gate_e=True, n_clusters=("S" if s == "mBRSET" else 1500), n_severe_ge3=7, gate_b={"3": "powered", "4": "not powered"}, fallback_share_n100_01=0.0)
             for s in STRATA}
    if label:
        h["label"] = label
        for k in ("h1_p_two_sided", "h1_decision", "h1_paper_pass", "branch", "N_b", "N_h"):
            h.pop(k)
    (d / "h1_h2.json").write_text(json.dumps(h))
    (d / "gates.json").write_text(json.dumps(dict(gates=gates, clusters=dict(n_pairs_applied=3), split=dict(n_mixed_clusters_dropped=0))))
    meta = dict(git_commit="x", seed=1)
    if label:
        meta.update(label=label, sens_run_id=run_id)
    (d / "meta.json").write_text(json.dumps(meta))


def make_item_run(d, item):
    """Synthetic S3a / S4 / S5 / S6 / S7 run directory (same files and fields as analysis/sensitivity/run_sens_s3s9.py writes)."""
    d.mkdir(parents=True)
    labs = {"s7": ["BRSET-Canon<-BRSET-Nikon", "BRSET-Nikon<-BRSET-Canon"], "s5": STRATA[:2], "s6": STRATA[:2]}.get(item, STRATA)
    rows = []
    for s in labs:
        for rule in ("rule_n", "refit_free"):
            for q in ("dL1", "dL3", "dL4", "dU"):
                rows.append(dict(stratum=s, n=100, rule=rule, quantity=q, est=-0.1, mc_se=0.002, lo=-0.2, hi=0.0))
    pd.DataFrame(rows).to_csv(d / "results.csv", index=False)
    h = dict(label="sensitivity", h2=dict(est=-0.5, mc_se=0.004, lo=-0.6, hi=-0.4, B=1000), fallback_share_01={s: 0.0 for s in labs})
    (d / "h1_h2.json").write_text(json.dumps(h))
    g = {s: dict(variant=dict(fallback_share_by_boundary=[0.0, 0.001, 0.02, 0.04])) for s in labs}
    (d / "gates.json").write_text(json.dumps(g))
    (d / "meta.json").write_text(json.dumps(dict(label="sensitivity", item=item)))


def main():
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        (t / "research").mkdir()
        (t / "research" / "FREEZE_MANIFEST.json").write_text('{"files": {}}')
        make_run(t / "confirm")
        make_run(t / "sens-a", label="sensitivity", run_id="convnext_tiny__pooled_public__s1")
        make_run(t / "sens-b", label="sensitivity", run_id="effv2s__pooled_public__s0")
        out = t / "summary.csv"
        # X-DISC and SESP01 synthetic inputs (same file names and fields as analysis/exploratory/x_disc.py and sesp01.py write)
        (t / "runs" / "x-disc-2026-11-26").mkdir(parents=True)
        assoc = {k: {"spearman_auc_k1_vs_L_after_01": -0.5, "spearman_auc_k1_vs_L_ship_01": 0.1, "spearman_auc_k1_vs_gain_01": 0.2, "n_cells": 12, "grain": "g"} for k in ("all_32_cells",)}
        (t / "runs" / "x-disc-2026-11-26" / "summary.json").write_text(json.dumps(dict(associations=assoc, per_dataset_median={s: dict(median_auc_k1=0.9, median_L_ship_01=0.3, median_L_after_01=0.2) for s in STRATA})))
        pd.DataFrame([dict(backbone="bb", dataset="brset", auc_k1=0.9, auc_k1_lo=0.89, auc_k1_hi=0.91, n_cells_averaged=2, L_ship_01=0.4, gain_01=0.2, L_after_01=0.2)]).to_csv(t / "runs" / "x-disc-2026-11-26" / "disc_backbone_dataset.csv", index=False)
        (t / "runs" / "sesp01-2026-11-26").mkdir(parents=True)
        pd.DataFrame([dict(stratum="mBRSET", rule="rule_n", dSe1=0.1, dSe1_lo=0.05, dSe1_hi=0.15, dSp1=-0.08, dSp1_lo=-0.1, dSp1_hi=-0.06, Se1_shipped=0.6, Sp1_shipped=0.9, Se1_rule=0.7, Sp1_rule=0.82)]).to_csv(t / "runs" / "sesp01-2026-11-26" / "sesp01.csv", index=False)
        for it in ("s3a", "s4", "s5", "s6", "s7"):
            make_item_run(t / f"sens-{it}", it)
        L = W.build(t, t / "confirm", [t / "sens-a", t / "sens-b"] + [t / f"sens-{it}" for it in ("s3a", "s4", "s5", "s6", "s7")], out)
        df = pd.read_csv(out, dtype=str, keep_default_na=False)
        assert list(df.columns) == W.COLS
        assert df.key.is_unique and df.freeze_hash.nunique() == 1 and df.freeze_hash.iloc[0] == W.md5_file(t / "research" / "FREEZE_MANIFEST.json")
        r = df.set_index("key")
        # Holm over 4: 0.004, 0.012, 0.04, 0.2
        for s, v in zip(["brset_canon", "brset_nikon", "mbrset", "deepdrid"], [0.004, 0.012, 0.04, 0.2]):
            assert abs(float(r.loc[f"h1.{s}.b01.rule_n.n100.dL.p_holm", "value"]) - v) < 1e-9, s
        assert r.loc["h1.deepdrid.b01.rule_n.n100.decision", "value"] == "not rejected"
        assert r.loc["h1.brset_canon.b01.rule_n.n100.dL", "status"] == "confirmatory"
        assert r.loc["x.brset_canon.b01.rule_n.n50.dL", "family_id"] == "X-BUDGET"
        assert r.loc["d.brset_canon.b23.rule_n.n100.dL", "family_id"] == "D-HARM"
        assert r.loc["x.brset_canon.b01.rule_n.n100.chg01", "family_id"] == "X-CLIN"
        assert r.loc["x.brset_canon.b01.refit_free.n100.dL", "family_id"] == "X-COMP"
        assert r.loc["h2.brset.severe.refit_free_minus_rule_n.n100.mean_D", "family_id"] == "D-H2"
        # small cells: a raw integer 1..10 in a gates record is S; 0 and >= 11 are shown
        assert r.loc["gates.brset_canon.n_severe_ge3", "value"] == "S" and r.loc["gates.brset_canon.n_clusters", "value"] == "1500"
        # sensitivity: no p, no adjusted p, family S1 / S2
        sens = df[df.status == "sensitivity"]
        assert set(sens.family_id) == {"S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8", "S9"} and not sens.key.str.contains("p_").any()
        for k in ("s3a.mbrset.b01.rule_n.n100.dL", "s4.deepdrid.b01.rule_n.n100.fallback_share", "s5.brset.severe.refit_free_minus_rule_n.n100.mean_D",
                  "s6.brset_nikon.b23.refit_free.n100.dL", "s7.brset_canon_from_brset_nikon.severe.refit_free.n100.dU", "s8.deepdrid.b01.rule_n.n200.dL",
                  "s9.mbrset.b01.rule_t1.n100.dL"):
            assert r.loc[k, "status"] == "sensitivity", k
        assert "few held-out clusters" in r.loc["s8.deepdrid.b01.rule_n.n200.dL", "unit"] and "few held-out" not in r.loc["s8.deepdrid.b01.rule_n.n100.dL" if "s8.deepdrid.b01.rule_n.n100.dL" in r.index else "s8.deepdrid.b01.rule_n.n50.dL", "unit"]
        assert (df[df.status != "confirmatory"].key.str.contains("p_holm")).sum() == 0
        assert r.loc["x.disc.bb.brset.auc_k1", "family_id"] == "X-DISC" and r.loc["x.disc.bb.brset.auc_k1", "ci_lo"] == "0.89" and r.loc["x.disc.assoc.all_32_cells.spearman_auc_k1_vs_L_after_01", "status"] == "exploratory"
        assert r.loc["sesp.mbrset.b01.rule_n.n100.dSe1", "status"] == "display" and r.loc["sesp.mbrset.b01.rule_n.n100.Se1_rule", "family_id"] == "SESP01"
        # a tampered decision must stop the writer
        make_run(t / "bad", dec={"BRSET-Canon": "not rejected", "BRSET-Nikon": "beneficial", "mBRSET": "beneficial", "DeepDRiD": "not rejected"})
        try:
            W.build(t, t / "bad", [], t / "bad.csv")
        except AssertionError:
            pass
        else:
            raise SystemExit("FAIL: tampered decision not caught")
    print("test_write_ledger: OK")


if __name__ == "__main__":
    main()
