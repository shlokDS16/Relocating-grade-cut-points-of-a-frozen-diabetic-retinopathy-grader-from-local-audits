"""Freeze check: the confirmatory entry point stops unless every frozen file is present with its recorded md5 (P3_CONTRACT C4)."""
import glob
import hashlib
import json
import subprocess
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "research" / "FREEZE_MANIFEST.json"
REQUIRED_GLOBS = ["research/PREREG.md", "research/POWER.md", "research/CLAIM_TYPES.md", "research/EXPERIMENT_PLAN.md", "src/run/*.py",
                  "src/run/design_constants.json", "tests/*.py", "analysis/verify/*.py", "results/frozen/*.csv", "results/frozen/inputs_sha256.csv"]  # C7.10, m7


def _digest(p, algo):
    h = hashlib.new(algo)
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def md5_of(p):
    return _digest(p, "md5")


def sha256_of(p):
    return _digest(p, "sha256")


def check_manifest(root, manifest, required_globs=()):
    """Stop (SystemExit) if the manifest is missing, a listed file is missing or its md5 changed, or a file matching a
    required glob is not listed. Manifest JSON: {"files": {"relative/path": "md5", ...}}. Returns the parsed manifest."""
    root, manifest = Path(root), Path(manifest)
    if not manifest.is_file():
        raise SystemExit(f"FREEZE REFUSED: manifest missing ({manifest}). No confirmatory run before the freeze is recorded.")
    data = json.loads(manifest.read_text(encoding="utf-8"))
    files = {k.replace("\\", "/"): v for k, v in data.get("files", {}).items()}
    problems = []
    for rel, md5 in files.items():
        p = root / rel
        if not p.is_file():
            problems.append(f"missing: {rel}")
        elif md5_of(p) != md5:
            problems.append(f"md5 changed: {rel}")
    for g in required_globs:
        hits = sorted(Path(h).resolve().relative_to(root.resolve()).as_posix() for h in glob.glob(str(root / g)))
        if not hits:
            problems.append(f"no file matches required glob: {g}")
        for h in hits:
            if h not in files:
                problems.append(f"not in manifest: {h}")
    if problems:
        raise SystemExit("FREEZE REFUSED:\n  " + "\n  ".join(problems))
    return data


def write_meta(rundir, seed, inputs, extra=None):
    """runs/<id>/meta.json: git commit, input sha256, seed, time from the system clock."""
    rundir = Path(rundir)
    rundir.mkdir(parents=True, exist_ok=True)
    try:
        commit = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True, timeout=20).stdout.strip()
    except Exception:
        commit = "unknown"
    meta = dict(git_commit=commit, seed=seed, time=datetime.now().astimezone().isoformat(timespec="seconds"),
                inputs_sha256={str(p): sha256_of(p) for p in inputs}, **(extra or {}))
    (rundir / "meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    return meta


def build_manifest(root=ROOT, globs=REQUIRED_GLOBS):
    """{"files": {relative path: md5}} for every file matching the required globs (the controller writes it to MANIFEST at the freeze)."""
    root = Path(root)
    files = {}
    for g in globs:
        for h in sorted(glob.glob(str(root / g))):
            files[Path(h).resolve().relative_to(root.resolve()).as_posix()] = md5_of(h)
    return {"files": files}
