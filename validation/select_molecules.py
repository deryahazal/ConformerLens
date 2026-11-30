"""Molecule selection for the pre-registered validation (see PREREGISTRATION.md, section 4).

    py -3.13 -I validation/select_molecules.py benchmark-keys <benchmark molecules.smi>
    py -3.13 -I validation/select_molecules.py arm-a <benchmark/results/per_molecule.csv> <benchmark molecules.smi>
    py -3.13 -I validation/select_molecules.py arm-b <source smiles file> --url URL --retrieved YYYY-MM-DD

All settings come from protocol.json. Requires RDKit. Writes into validation/ and validation/selection/.
A source file has one molecule per line: SMILES first, an identifier second (whitespace separated).
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import random
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
PROTOCOL = json.loads((HERE / "protocol.json").read_text(encoding="utf-8"))
SELECTION = HERE / "selection"
NITRO = Chem.MolFromSmarts("[N+](=O)[O-]")


def read_smiles(path):
    """(SMILES, identifier) pairs from a SMILES text file or an SDF file (.sdf or .sdf.gz; ID = record title)."""
    name = str(path).lower()
    if name.endswith((".sdf", ".sdf.gz")):
        import gzip
        opener = gzip.open if name.endswith(".gz") else open
        with opener(path, "rb") as fh:
            for mol in Chem.ForwardSDMolSupplier(fh, removeHs=True):
                if mol is not None:
                    yield Chem.MolToSmiles(mol), mol.GetProp("_Name").strip()
        return
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.split()
        if len(parts) >= 2 and not line.startswith("#"):
            yield parts[0], parts[1]


def connectivity_key(mol):
    return Chem.MolToInchiKey(mol)[:14]


def passes(mol, f):
    """True when the molecule meets every arm-B filter in protocol.json."""
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        return False
    if any(a.GetSymbol() not in f["elements"] for a in mol.GetAtoms()):
        return False
    if Chem.GetFormalCharge(mol) != f["formal_charge"]:
        return False
    nitro = {i for match in mol.GetSubstructMatches(NITRO) for i in match}
    if any(a.GetFormalCharge() and a.GetIdx() not in nitro for a in mol.GetAtoms()):
        return False  # zwitterions and other charge-separated forms are not gas-phase neutrals
    if sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms()) != f["radicals"]:
        return False
    lo, hi = f["heavy_atoms"]
    if not lo <= mol.GetNumHeavyAtoms() <= hi:
        return False
    lo, hi = f["rotatable_bonds"]
    if not lo <= rdMolDescriptors.CalcNumRotatableBonds(mol) <= hi:
        return False
    if sum(a.GetSymbol() in ("N", "O") for a in mol.GetAtoms()) < f["min_N_plus_O"]:
        return False
    centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    return sum(1 for _, tag in centres if tag == "?") <= f["max_stereocenters_unassigned"]


def write_csv(path, rows):
    path.parent.mkdir(exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{path.relative_to(HERE)}: {len(rows)} molecules")


def benchmark_keys(smi):
    keys = sorted({connectivity_key(m) for s, _ in read_smiles(smi) if (m := Chem.MolFromSmiles(s)) is not None})
    (HERE / "benchmark_inchikeys.txt").write_text("\n".join(keys) + "\n", encoding="utf-8")
    print(f"benchmark_inchikeys.txt: {len(keys)} connectivity keys")


def arm_a(per_molecule, smi):
    cfg = PROTOCOL["selection"]["arm_A"]
    smiles = dict((name, s) for s, name in read_smiles(smi))
    with open(per_molecule, encoding="utf-8") as f:
        rows = [r for r in csv.DictReader(f) if r["molecule"] in smiles]
    rng = random.Random(cfg["seed"])
    chosen = []
    for stratum, at_risk in (("at_risk", True), ("not_at_risk", False)):
        pool = sorted(r["molecule"] for r in rows if (float(r["err_single"]) > PROTOCOL["label_threshold_D"]) == at_risk)
        rng.shuffle(pool)
        chosen += [(stratum, name) for name in pool[:cfg["strata"][stratum]]]
    err = {r["molecule"]: r["err_single"] for r in rows}
    write_csv(SELECTION / "arm_A.csv", [
        {"order": i, "molecule_id": name, "stratum": stratum, "smiles": smiles[name],
         "benchmark_err_single_D": err[name]} for i, (stratum, name) in enumerate(chosen, 1)])


def arm_b(source, url, retrieved):
    cfg, pilot_cfg = PROTOCOL["selection"]["arm_B"], PROTOCOL["selection"]["pilot"]
    excluded = set((HERE / "benchmark_inchikeys.txt").read_text(encoding="utf-8").split())
    pool, seen, counts = {}, set(), {"read": 0, "parsed": 0, "passed_filters": 0, "in_benchmark": 0}
    for smi, ident in read_smiles(source):
        counts["read"] += 1
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        counts["parsed"] += 1
        if not passes(mol, cfg["filters"]):
            continue
        counts["passed_filters"] += 1
        key = Chem.MolToInchiKey(mol)
        if key[:14] in excluded:
            counts["in_benchmark"] += 1
            continue
        if key not in seen:
            seen.add(key)
            pool[key] = (ident, Chem.MolToSmiles(mol), mol)
    keys = sorted(pool)  # a fixed order before shuffling makes the draw reproducible
    random.Random(cfg["seed"]).shuffle(keys)
    arm, rest = keys[:cfg["size"]], sorted(keys[cfg["size"]:])
    random.Random(pilot_cfg["seed"]).shuffle(rest)
    pilot = rest[:pilot_cfg["size"]]
    if len(arm) < cfg["size"] or len(pilot) < pilot_cfg["size"]:
        sys.exit(f"Only {len(keys)} eligible molecules; protocol needs {cfg['size'] + pilot_cfg['size']}.")

    def rows(keys_, prefix):
        out = []
        for i, k in enumerate(keys_, 1):
            ident, smi, mol = pool[k]
            out.append({"order": i, "molecule_id": f"{prefix}{i:03d}", "source_id": ident, "smiles": smi,
                        "inchikey": k, "heavy_atoms": mol.GetNumHeavyAtoms(),
                        "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol)})
        return out

    write_csv(SELECTION / "arm_B.csv", rows(arm, "B"))
    write_csv(SELECTION / "pilot.csv", rows(pilot, "P"))
    (SELECTION / "arm_B_source.json").write_text(json.dumps({
        "file": Path(source).name, "url": url, "retrieved": retrieved,
        "sha256": hashlib.sha256(Path(source).read_bytes()).hexdigest(),
        "rdkit": Chem.rdBase.rdkitVersion, "counts": {**counts, "eligible_unique": len(keys)}}, indent=1) + "\n",
        encoding="utf-8")
    print(json.dumps(counts))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    sub.add_parser("benchmark-keys").add_argument("smiles")
    a = sub.add_parser("arm-a")
    a.add_argument("per_molecule")
    a.add_argument("smiles")
    b = sub.add_parser("arm-b")
    b.add_argument("source")
    b.add_argument("--url", required=True)
    b.add_argument("--retrieved", required=True)
    args = p.parse_args()
    if args.cmd == "benchmark-keys":
        benchmark_keys(args.smiles)
    elif args.cmd == "arm-a":
        arm_a(args.per_molecule, args.smiles)
    else:
        arm_b(args.source, args.url, args.retrieved)
