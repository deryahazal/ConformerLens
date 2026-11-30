"""2D (graph-only) descriptors for every neutral benchmark molecule.

Usage:  py -3.13 -I benchmark/descriptors_2d.py <upstream_dir> <results_dir>

Reads the bond graph of one geometry file per molecule (conformers share the graph) and writes
descriptors_2d.csv. No 3D information is used.
"""
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
UP, RES = Path(sys.argv[1]), Path(sys.argv[2])
table = pd.read_csv(RES / "conformers.csv")
molecules = sorted(table[table.neutral == 1].molecule.unique())


def load(path):
    m = Chem.MolFromMolFile(str(path), removeHs=False)
    if m is None:  # hypervalent N/S drawn without charges: skip only the valence check
        m = Chem.MolFromMolFile(str(path), removeHs=False, sanitize=False)
        m.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES,
                         catchErrors=True)
    heavy = Chem.RemoveHs(m, sanitize=False)
    heavy.UpdatePropertyCache(strict=False)
    Chem.SanitizeMol(heavy, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES,
                     catchErrors=True)  # restores ring information
    return heavy


rows = []
for mol in molecules:
    first = sorted((UP / "geometries" / "Neutral_jobs" / mol).glob("*-opt.mol"))[0]
    m = load(first)
    rows.append({
        "molecule": mol,
        "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(m),
        "heavy_atoms": m.GetNumHeavyAtoms(),
        "rings": rdMolDescriptors.CalcNumRings(m),
        "frac_csp3": rdMolDescriptors.CalcFractionCSP3(m),
        "n_N_O": sum(a.GetSymbol() in ("N", "O") for a in m.GetAtoms()),
        "hba": rdMolDescriptors.CalcNumHBA(m),
        "hbd": rdMolDescriptors.CalcNumHBD(m),
        "tpsa": Descriptors.TPSA(m),
    })
pd.DataFrame(rows).to_csv(RES / "descriptors_2d.csv", index=False)
print(len(rows), "molecules ->", RES / "descriptors_2d.csv")
