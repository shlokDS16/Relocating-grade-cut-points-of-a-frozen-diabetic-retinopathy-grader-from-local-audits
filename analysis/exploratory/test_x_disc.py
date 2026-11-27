"""Synthetic test of x_disc.py (scratch folder only; nothing here is real data). Run: python analysis/exploratory/test_x_disc.py"""
import csv
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import x_disc as X  # noqa: E402


def main():
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        vf = ["backbone", "design", "dataset", "split_role", "n_images", "n_seeds", "auc_k1", "auc_k1_lo", "auc_k1_hi"]
        with open(t / "v.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=vf)
            w.writeheader()
            for ds, a in (("brset", 0.9), ("mbrset", 0.8), ("deepdrid", 0.7)):
                w.writerow(dict(backbone="bb", design="pooled_public", dataset=ds, split_role="external", n_images=100, n_seeds=3, auc_k1=a, auc_k1_lo=a - 0.01, auc_k1_hi=a + 0.01))
                w.writerow(dict(backbone="bb", design="pooled_public", dataset=ds, split_role="select", n_images=10, n_seeds=3, auc_k1=0.5, auc_k1_lo=0.4, auc_k1_hi=0.6))
        hf = ["grader", "stratum", "L_ship", "gain", "gain_lo", "gain_hi", "L_after_point"]
        with open(t / "h.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=hf)
            w.writeheader()
            for g in ("bb__pooled_public__s0 (primary)", "bb__pooled_public__s1"):
                for s, ls, ga in (("BRSET-Canon", 0.5, 0.3), ("BRSET-Nikon", 0.5, 0.3), ("mBRSET", 0.3, 0.02), ("DeepDRiD", 0.3, 0.05)):
                    w.writerow(dict(grader=g, stratum=s, L_ship=ls, gain=ga, gain_lo=ga - 0.01, gain_hi=ga + 0.01, L_after_point=ls - ga))
        cells = X.build(t / "v.csv", t / "h.csv")
        assert len(cells) == 8 and cells[0]["auc_k1"] == 0.9 and cells[0]["dataset"] == "brset" and cells[0]["grader"] == "bb__pooled_public__s0"
        assert [c["auc_k1"] for c in cells if c["stratum"] == "mBRSET"] == [0.8, 0.8]
        col = X.collapse(cells)
        assert len(col) == 3 and abs([c for c in col if c["dataset"] == "brset"][0]["L_after_01"] - 0.2) < 1e-9
        assert abs(X.spearman([1, 2, 3, 4], [4, 3, 2, 1]) + 1) < 1e-12 and abs(X.spearman([1, 2, 2, 4], [1, 2, 2, 4]) - 1) < 1e-12
        with open(t / "v2.csv", "w", newline="") as f:  # duplicate row must stop the join
            w = csv.DictWriter(f, fieldnames=vf)
            w.writeheader()
            for _ in range(2):
                w.writerow(dict(backbone="bb", design="pooled_public", dataset="brset", split_role="external", n_images=1, n_seeds=1, auc_k1=0.9, auc_k1_lo=0.8, auc_k1_hi=0.95))
        try:
            X.build(t / "v2.csv", t / "h.csv")
        except AssertionError:
            pass
        else:
            raise SystemExit("FAIL: ambiguous join not caught")
    print("test_x_disc: OK")


if __name__ == "__main__":
    main()
