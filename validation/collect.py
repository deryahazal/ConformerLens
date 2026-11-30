"""Gather the pipeline results of one selection into a single JSON file for analyze.py.

    py -3.13 -I validation/collect.py <work_dir> validation/selection/arm_B.csv collected_arm_B.json

Standard library and conformerlens only. A molecule is "ok" when CREST, every cheap dipole and every
selected reference calculation finished; otherwise it is recorded as failed with the first missing stage.
"""
import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "pipeline"))
from stages import PROTOCOL, orca_result  # noqa: E402

sys.path.insert(0, str(HERE.parent))
from conformerlens.crest import read_xtb_dipole  # noqa: E402


def xtb_dipole(path):
    try:
        return read_xtb_dipole(path)[0]
    except (ValueError, OSError):
        return None


def mrrho_correction(path):
    """G - E (hartree) from an xtb --hess output, or None. Exploratory; parsed leniently."""
    path = Path(path)
    if not path.exists():
        return None
    g = e = None
    for line in path.read_bytes().decode("utf-8", errors="replace").splitlines():
        up = line.upper()
        numbers = [t for t in line.replace("|", " ").replace("::", " ").split() if _is_float(t)]
        if "TOTAL FREE ENERGY" in up and numbers:
            g = float(numbers[0])
        elif "TOTAL ENERGY" in up and numbers:
            e = float(numbers[0])
    return None if g is None or e is None else g - e


def _is_float(token):
    try:
        float(token)
        return True
    except ValueError:
        return False


def collect_molecule(mol_dir):
    rec = {"status": "ok", "conformers": []}
    failed = mol_dir / "failed.txt"
    if failed.exists():
        rec["failure_log"] = failed.read_text(encoding="utf-8").strip()
    if not (mol_dir / "conformers.json").exists():
        rec["status"] = "failed: crest"
        return rec
    table = json.loads((mol_dir / "conformers.json").read_text(encoding="utf-8"))
    selected = {}
    for stage in ("reference", "dlpno_optional"):
        f = mol_dir / f"{stage}_selected.json"
        selected[stage] = set(json.loads(f.read_text())) if f.exists() else set()
    for row in table:
        c = mol_dir / row["conformer"]
        cheap = orca_result(c / "cheap_dipole.out")
        pre = orca_result(c / "prescreen.out")
        ref = orca_result(c / "reference.out") if row["conformer"] in selected["reference"] else None
        dlpno = orca_result(c / "dlpno_optional.out") if row["conformer"] in selected["dlpno_optional"] else None
        rec["conformers"].append({
            "id": row["conformer"], "gfn2_hartree": row["gfn2_hartree"],
            "b973c_dipole": cheap[1] if cheap else None, "xtb_dipole": xtb_dipole(c / "xtb.out"),
            "prescreen_hartree": pre[0] if pre else None,
            "in_reference": row["conformer"] in selected["reference"],
            "reference_hartree": ref[0] if ref else None, "reference_dipole": ref[1] if ref else None,
            "dlpno_hartree": dlpno[0] if dlpno else None, "mrrho_hartree": mrrho_correction(c / "hess.out")})
    confs = rec["conformers"]
    if any(c["b973c_dipole"] is None for c in confs):
        rec["status"] = "failed: cheap_dipole"
    elif not selected["reference"]:
        rec["status"] = "failed: prescreen"
    elif any(c["in_reference"] and (c["reference_hartree"] is None or c["reference_dipole"] is None) for c in confs):
        rec["status"] = "failed: reference"
    return rec


def main(work, selection, out):
    work = Path(work)
    with open(selection, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    molecules = []
    for row in rows:
        rec = {"molecule_id": row["molecule_id"], "order": int(row["order"]), "smiles": row["smiles"]}
        if "benchmark_err_single_D" in row:
            rec["benchmark_err_single_D"] = float(row["benchmark_err_single_D"])
        folder = work / row["molecule_id"]
        rec.update(collect_molecule(folder) if folder.exists() else {"status": "failed: not run", "conformers": []})
        molecules.append(rec)
    Path(out).write_text(json.dumps({"protocol_version": PROTOCOL["protocol_version"],
                                     "selection": Path(selection).name, "molecules": molecules}, indent=1) + "\n",
                         encoding="utf-8")
    ok = sum(m["status"] == "ok" for m in molecules)
    print(f"{ok}/{len(molecules)} molecules complete -> {out}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
