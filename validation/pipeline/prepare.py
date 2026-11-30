"""Create one folder per selected molecule with an RDKit start structure for CREST.

    py -3.13 -I validation/pipeline/prepare.py validation/selection/pilot.csv work

Writes <work>/<molecule_id>/{start.xyz, molecule.json} and appends the folder names to
<work>/molecules.txt (the list the SLURM template reads). Existing folders are left untouched.
Requires RDKit. Embedding settings come from validation/protocol.json.
"""
import csv
import json
from pathlib import Path
import sys

from rdkit import Chem
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parents[2]
PROTOCOL = json.loads((ROOT / "validation" / "protocol.json").read_text(encoding="utf-8"))


def start_structure(smiles, seed):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise ValueError("embedding failed")
    conf = mol.GetConformer()
    lines = [str(mol.GetNumAtoms()), smiles]
    for atom in mol.GetAtoms():
        p = conf.GetAtomPosition(atom.GetIdx())
        lines.append(f"{atom.GetSymbol():<2s} {p.x:14.8f} {p.y:14.8f} {p.z:14.8f}")
    return "\n".join(lines) + "\n", Chem.GetFormalCharge(mol)


def main(selection, work):
    work = Path(work)
    work.mkdir(exist_ok=True)
    seed = PROTOCOL["pipeline"]["embedding"]["seed"]
    listed = (work / "molecules.txt").read_text().split() if (work / "molecules.txt").exists() else []
    with open(selection, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        folder = work / row["molecule_id"]
        if not folder.exists():
            folder.mkdir()
            try:
                xyz, charge = start_structure(row["smiles"], seed)
            except ValueError as exc:
                (folder / "failed.txt").write_text(f"embedding: {exc}\n", encoding="utf-8")
                print(f"{row['molecule_id']}: embedding failed")
                continue
            (folder / "start.xyz").write_text(xyz, encoding="utf-8", newline="\n")
            (folder / "molecule.json").write_text(json.dumps(
                {"molecule_id": row["molecule_id"], "smiles": row["smiles"], "charge": charge, "multiplicity": 1,
                 "selection": Path(selection).name, "order": int(row["order"])}, indent=1) + "\n", encoding="utf-8")
        if row["molecule_id"] not in listed:
            listed.append(row["molecule_id"])
    (work / "molecules.txt").write_text("\n".join(listed) + "\n", encoding="utf-8", newline="\n")
    print(f"{len(rows)} molecules prepared in {work}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
