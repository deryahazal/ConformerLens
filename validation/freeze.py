"""Record SHA-256 hashes of every pre-registered file (PREREGISTRATION.md, section 9).

    py -3.13 -I validation/freeze.py          writes validation/FROZEN.sha256
    py -3.13 -I validation/freeze.py --check  verifies that nothing changed since freezing
"""
import hashlib
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FILES = ["validation/PREREGISTRATION.md", "validation/protocol.json", "validation/benchmark_inchikeys.txt",
         "validation/select_molecules.py", "validation/collect.py", "validation/analyze.py",
         "validation/pipeline/prepare.py", "validation/pipeline/stages.py", "validation/pipeline/run_molecule.sh",
         "validation/selection/arm_A.csv", "validation/selection/arm_B.csv", "validation/selection/pilot.csv",
         "validation/selection/arm_B_source.json", "conformerlens/core.py", "conformerlens/crest.py"]


def digest(rel):
    # line endings are normalised so a Windows checkout gives the same hashes as Linux
    return hashlib.sha256((ROOT / rel).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


if __name__ == "__main__":
    target = HERE / "FROZEN.sha256"
    if "--check" in sys.argv:
        bad = [line for line in target.read_text().splitlines()
               if line and digest(line.split("  ", 1)[1]) != line.split("  ", 1)[0]]
        print("\n".join(f"CHANGED: {b.split('  ', 1)[1]}" for b in bad) or "All frozen files unchanged.")
        sys.exit(1 if bad else 0)
    missing = [f for f in FILES if not (ROOT / f).exists()]
    if missing:
        sys.exit("Cannot freeze yet; missing: " + ", ".join(missing))
    target.write_text("".join(f"{digest(f)}  {f}\n" for f in FILES), encoding="utf-8", newline="\n")
    print(f"{len(FILES)} files recorded in {target.relative_to(ROOT)}")
