"""Steps between the external programs of the validation pipeline (called by run_molecule.sh).

    python3 stages.py split <molecule_dir>            keep the lowest CREST conformers, one folder each
    python3 stages.py orca-inputs <molecule_dir> <stage> <threads> <maxcore_MB>
    python3 stages.py status <work_dir>               completion table of all molecules

Stages and their selection rules come from validation/protocol.json. Standard library and conformerlens only.
"""
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from conformerlens.crest import read_ensemble, read_xtb_dipole  # noqa: E402
from conformerlens.inputs import TO_KCAL  # noqa: E402

PROTOCOL = json.loads((ROOT / "validation" / "protocol.json").read_text(encoding="utf-8"))
STAGES = PROTOCOL["pipeline"]["stages"]
HARTREE = TO_KCAL["hartree"]


def orca_result(path):
    """(final energy in hartree, dipole magnitude in debye) of a finished ORCA run, or None."""
    path = Path(path)
    if not path.exists():
        return None
    text = path.read_bytes().decode("utf-8", errors="replace")
    if "ORCA TERMINATED NORMALLY" not in text:
        return None
    energy = dipole = None
    for line in text.splitlines():
        if "FINAL SINGLE POINT ENERGY" in line:
            energy = float(line.split()[-1])
        elif line.strip().startswith("Magnitude (Debye)"):
            dipole = float(line.split()[-1])
    return None if energy is None else (energy, dipole)


def conformers(mol_dir):
    return json.loads((Path(mol_dir) / "conformers.json").read_text(encoding="utf-8"))


def split(mol_dir):
    mol_dir = Path(mol_dir)
    structures, _ = read_ensemble(mol_dir / "crest_conformers.xyz")
    order = sorted(range(len(structures)), key=lambda i: structures[i]["energy"])
    kept = order[:PROTOCOL["pipeline"]["crest"]["max_conformers"]]
    table = []
    for n, i in enumerate(kept, 1):
        cid = f"conf_{n:03d}"
        (mol_dir / cid).mkdir(exist_ok=True)
        (mol_dir / cid / "conf.xyz").write_text(structures[i]["block"], encoding="utf-8", newline="\n")
        table.append({"conformer": cid, "crest_position": i + 1, "gfn2_hartree": structures[i]["energy"]})
    (mol_dir / "conformers.json").write_text(json.dumps(table, indent=1) + "\n", encoding="utf-8")
    print(f"{mol_dir.name}: {len(structures)} CREST conformers, {len(kept)} kept")


def selected(mol_dir, stage):
    """Conformers a stage runs on, following protocol.json."""
    confs = [c["conformer"] for c in conformers(mol_dir)]
    if stage in ("cheap_dipole", "prescreen"):
        return confs
    previous = {"reference": "prescreen", "dlpno_optional": "reference"}[stage]
    rule = STAGES[stage]
    energies = {}
    for c in confs:
        res = orca_result(Path(mol_dir) / c / f"{previous}.out")
        if res is not None:
            energies[c] = res[0]
    if not energies:
        raise SystemExit(f"{Path(mol_dir).name}: no finished {previous} results to select from")
    low = min(energies.values())
    inside = sorted((e, c) for c, e in energies.items() if (e - low) * HARTREE <= rule["window_kcal"])
    return [c for _, c in inside[:rule["max_conformers"]]]


def orca_inputs(mol_dir, stage, threads, maxcore):
    mol_dir = Path(mol_dir)
    meta = json.loads((mol_dir / "molecule.json").read_text(encoding="utf-8"))
    chosen = selected(mol_dir, stage)
    for c in chosen:
        (mol_dir / c / f"{stage}.inp").write_text(
            f"{STAGES[stage]['orca_keywords']}\n%pal nprocs {threads} end\n%maxcore {maxcore}\n"
            f"* xyzfile {meta['charge']} {meta['multiplicity']} conf.xyz\n", encoding="utf-8", newline="\n")
    (mol_dir / f"{stage}_selected.json").write_text(json.dumps(chosen) + "\n", encoding="utf-8")
    print(" ".join(chosen))


def status(work):
    stages = ["crest", "xtb", "cheap_dipole", "prescreen", "reference"]
    print("molecule\t" + "\t".join(stages) + "\tfailed")
    for mol_dir in sorted(p for p in Path(work).iterdir() if (p / "molecule.json").exists()):
        cells = ["yes" if (mol_dir / "crest_conformers.xyz").exists() else "no"]
        if (mol_dir / "conformers.json").exists():
            confs = [c["conformer"] for c in conformers(mol_dir)]
            xtb = 0
            for c in confs:
                try:
                    read_xtb_dipole(mol_dir / c / "xtb.out")
                    xtb += 1
                except (ValueError, OSError):
                    pass
            cells.append(f"{xtb}/{len(confs)}")
            for st in stages[2:]:
                sel = mol_dir / f"{st}_selected.json"
                todo = json.loads(sel.read_text()) if sel.exists() else (confs if st != "reference" else [])
                done = sum(orca_result(mol_dir / c / f"{st}.out") is not None for c in todo)
                cells.append(f"{done}/{len(todo)}" if todo else "-")
        else:
            cells += ["-"] * 4
        failed = (mol_dir / "failed.txt").read_text().strip().replace("\n", "; ") if (mol_dir / "failed.txt").exists() else ""
        print(mol_dir.name + "\t" + "\t".join(cells) + "\t" + failed)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "split":
        split(sys.argv[2])
    elif cmd == "orca-inputs":
        orca_inputs(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
    elif cmd == "status":
        status(sys.argv[2])
    else:
        raise SystemExit(__doc__)
