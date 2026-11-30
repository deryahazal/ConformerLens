"""Check the dipole-to-conformer mapping and the energy sign conventions.

Usage:  py -3.13 -I benchmark/validate_mapping.py <upstream_dir> <results_dir>

1. Independent check of the B3LYP mapping: a Gasteiger-charge dipole computed by
   RDKit from each conformer's own geometry file must rank the conformers of a
   molecule the same way as the mapped B3LYP dipoles, far better than shuffled labels.
2. Every other dipole method must agree conformer by conformer with B3LYP.
3. Every energy column must order conformers in the same direction as DLPNO-CCSD(T).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem  # noqa: F401  (registers Gasteiger)
from scipy.stats import spearmanr

RDLogger.DisableLog("rdApp.*")
UP, RES = Path(sys.argv[1]), Path(sys.argv[2])
df = pd.read_csv(RES / "conformers.csv")
neu = df[df.neutral == 1].copy()
out = []
rng = np.random.default_rng(2026)


def gasteiger_dipole(mol_id, cid):
    path = UP / "geometries" / "Neutral_jobs" / mol_id / f"{cid}-opt.mol"
    m = Chem.MolFromMolFile(str(path), removeHs=False, sanitize=True)
    if m is None:  # e.g. hypervalent N/S drawn without charges: skip only the valence check
        m = Chem.MolFromMolFile(str(path), removeHs=False, sanitize=False)
        if m is None:
            return np.nan
        m.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES,
                         catchErrors=True)
    Chem.rdPartialCharges.ComputeGasteigerCharges(m)
    q = np.array([a.GetDoubleProp("_GasteigerCharge") for a in m.GetAtoms()])
    if not np.all(np.isfinite(q)):
        return np.nan
    xyz = m.GetConformer().GetPositions()
    return float(np.linalg.norm((q - q.mean()) @ xyz) * 4.80320)  # e*Angstrom -> debye


neu["mu_gasteiger"] = [gasteiger_dipole(m, c) for m, c in zip(neu.molecule, neu.conformer, strict=True)]
neu.to_csv(RES / "conformers_neutral_with_proxy.csv", index=False)

# 1. Independent check of the B3LYP mapping
obs, null, best = [], [], 0
for _mol, g in neu.dropna(subset=["mu_b3lyp", "mu_gasteiger"]).groupby("molecule"):
    if len(g) < 4 or np.ptp(g.mu_b3lyp) < 1.0:
        continue
    a, b = g.mu_b3lyp.to_numpy(), g.mu_gasteiger.to_numpy()
    r = spearmanr(a, b).statistic
    obs.append(r)
    null.append(np.mean([spearmanr(rng.permutation(a), b).statistic for _ in range(50)]))
    shifts = [spearmanr(np.roll(a, k), b).statistic for k in range(len(a))]
    best += int(np.argmax(shifts) == 0)
out.append("1. B3LYP mapping vs independent Gasteiger dipole from each geometry file")
out.append(f"   molecules (>=4 conformers, B3LYP range >= 1 D): {len(obs)}")
out.append(f"   median within-molecule Spearman: mapped {np.median(obs):.3f}  vs shuffled {np.median(null):.3f}")
out.append(f"   mapped order is the best of all cyclic shifts in {best}/{len(obs)} molecules")

# 2. Other dipole methods vs B3LYP, conformer by conformer
out.append("2. Per-conformer agreement with B3LYP dipoles (neutral molecules)")
for m in ["pbe", "wb97x", "b973c", "pbeh3c", "mp2", "dlpno"]:
    d = neu.dropna(subset=["mu_b3lyp", f"mu_{m}"])
    diff = (d[f"mu_{m}"] - d.mu_b3lyp).abs()
    rs = [spearmanr(g.mu_b3lyp, g[f"mu_{m}"]).statistic for _, g in d.groupby("molecule")
          if len(g) >= 4 and np.ptp(g.mu_b3lyp) >= 1.0]
    out.append(f"   {m:7s} n={len(d):5d} median|diff| {diff.median():.3f} D  p99 {diff.quantile(.99):.3f} D"
               f"  >1 D: {(diff > 1).sum():3d}  median within-molecule Spearman {np.median(rs):.3f}")

# 3. Energy sign conventions vs DLPNO-CCSD(T)
out.append("3. Energy columns: median within-molecule Spearman of stability vs DLPNO (must be > 0)")
ecols = [c for c in df.columns if c.startswith("E_") and c != "E_dlpno"]
for c in ecols:
    rs = [spearmanr(g.E_dlpno, g[c]).statistic for _, g in df.dropna(subset=["E_dlpno", c]).groupby("molecule")
          if len(g) >= 4]
    out.append(f"   {c:12s} {np.nanmedian(rs):+.3f}  (n molecules {len(rs)})")

text = "\n".join(out)
(RES / "validation.txt").write_text(text + "\n", encoding="utf-8")
print(text)
