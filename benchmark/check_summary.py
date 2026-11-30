"""Re-run analysis.py on the committed tables and compare with the committed summary.json.

Usage:  py -3.13 -I benchmark/check_summary.py benchmark/results

Needs numpy, pandas and scikit-learn only (no upstream data, RDKit or matplotlib).
Numbers may differ by at most TOL, to allow for library versions.
"""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

TOL = 1e-3
INPUTS = ("conformers_neutral_with_proxy.csv", "descriptors_2d.csv")  # analysis.py also imports ../conformerlens


def compare(a, b, path="summary"):
    if isinstance(a, dict) and isinstance(b, dict):
        if a.keys() != b.keys():
            return [f"{path}: keys differ {sorted(set(a) ^ set(b))}"]
        return [m for k in a for m in compare(a[k], b[k], f"{path}.{k}")]
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [f"{path}: length {len(a)} != {len(b)}"]
        return [m for i, (x, y) in enumerate(zip(a, b, strict=True)) for m in compare(x, y, f"{path}[{i}]")]
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        return [] if abs(a - b) <= TOL else [f"{path}: {a} != {b}"]
    return [] if a == b else [f"{path}: {a!r} != {b!r}"]


results = Path(sys.argv[1])
with tempfile.TemporaryDirectory() as d:
    for name in INPUTS:
        shutil.copy(results / name, d)
    subprocess.run([sys.executable, "-I", str(Path(__file__).with_name("analysis.py")), d],
                   check=True, stdout=subprocess.DEVNULL)
    fresh = json.loads((Path(d) / "summary.json").read_text(encoding="utf-8"))
committed = json.loads((results / "summary.json").read_text(encoding="utf-8"))
problems = compare(committed, fresh)
print("\n".join(problems) if problems else "summary.json reproduced from the committed tables.")
sys.exit(1 if problems else 0)
