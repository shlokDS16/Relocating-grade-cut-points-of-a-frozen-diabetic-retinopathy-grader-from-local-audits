"""Environment record (FR-B-S11): runs/env-2026-11-26/env.json with the Python and package versions of the interpreter that runs the paper's scripts
(numpy, pandas, pyarrow, matplotlib), the platform, the git commit and the time. The earlier run meta.json files carry no versions and the frozen
src/run/freeze.py (hashed in the manifest) cannot be changed; this record is taken on the same machine and interpreter after the runs (limit: it is
not stamped inside each run). Usage: python analysis/ledger/record_env.py [--out DIR]"""
import argparse
import importlib.metadata as im
import json
import platform
import subprocess
import sys
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "runs" / "env-2026-11-26"))
    a = ap.parse_args()
    commit = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True, timeout=20).stdout.strip()
    env = dict(python=platform.python_version(), implementation=platform.python_implementation(), platform=platform.platform(), executable=sys.executable,
               packages={k: im.version(k) for k in ("numpy", "pandas", "pyarrow", "matplotlib")}, git_commit=commit,
               time=datetime.now().astimezone().isoformat(timespec="seconds"),
               note="taken after the confirmatory, sensitivity and display runs on the same machine; the run meta.json files carry no versions")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "env.json").write_text(json.dumps(env, indent=1, sort_keys=True), encoding="utf-8", newline="\n")
    print("wrote", out / "env.json")


if __name__ == "__main__":
    main()
