"""Write the ConformerLens example inputs from the conformer benchmark.

Usage:  py -3.13 -I benchmark/make_examples.py <upstream_dir> <results_dir> <package_examples_dir>

- cnbpct_b3lyp.csv / cnbpct_dlpno.csv: all 10 conformers of omegacsd_CNBPCT with
  absolute electronic energies (hartree) and full-precision B3LYP-D3BJ/def2-TZVP dipoles.
- screen_demo.csv: 11 molecules x 10 conformers with GFN2-xTB energies and B97-3c dipoles,
  the cheap inputs of the screening analysis in benchmark/RESULTS.md.
"""
import csv
import sys
from pathlib import Path

import pandas as pd

UP, RES, EX = (Path(a) for a in sys.argv[1:4])
REV = "0109c8ec7cff3c10d3617ed65392fffc81492755"
COLS = ["molecule_id", "state_id", "conformer_id", "charge", "multiplicity", "energy", "energy_unit",
        "energy_kind", "temperature_K", "energy_protocol", "environment", "standard_state",
        "property_name", "property_value", "property_unit", "property_protocol",
        "degeneracy", "geometry_file", "source"]
SOURCE = f"Folmsbee-Hutchison doi:10.1002/qua.26381, conformer-benchmark@{REV[:7]}"
table = pd.read_csv(RES / "conformers.csv")


def total_energies(fname, mol):
    out = {}
    for line in open(UP / "energies" / fname):
        p = line.split()
        if p[0] == mol:
            out[p[1].split("-")[0]] = p[-1]  # keep the source text, full precision
    return out


def write(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(path.name, len(rows), "rows")


# CNBPCT, full ensemble
mol = "omegacsd_CNBPCT"
sub = table[table.molecule == mol].sort_values("conformer")
(EX / "geometries").mkdir(exist_ok=True)
for cid in sub.conformer:
    # a Windows checkout may have converted the upstream LF files to CRLF; restore LF
    data = (UP / "geometries" / "Neutral_jobs" / mol / f"{cid}-opt.mol").read_bytes().replace(b"\r\n", b"\n")
    dst = EX / "geometries" / f"{cid}-opt.mol"
    if dst.exists() and dst.read_bytes() != data:
        raise SystemExit(f"{dst} differs from upstream; refusing to overwrite")
    dst.write_bytes(data)
for tag, fname, protocol in (("b3lyp", "b3lyp-tz.txt", "B3LYP-D3BJ_def2-TZVP"),
                             ("dlpno", "ccsdt.txt", "DLPNO-CCSD(T)_cc-pVTZ")):
    e = total_energies(fname, mol)
    rows = [{"molecule_id": mol, "state_id": "neutral_ground", "conformer_id": r.conformer, "charge": 0,
             "multiplicity": 1, "energy": e[r.conformer], "energy_unit": "hartree", "energy_kind": "electronic",
             "temperature_K": "298.15", "energy_protocol": protocol, "environment": "gas",
             "standard_state": "not_applicable_E", "property_name": "dipole magnitude",
             "property_value": f"{r.mu_b3lyp:.5f}", "property_unit": "D",
             "property_protocol": "B3LYP-D3BJ_def2-TZVP", "degeneracy": 1,
             "geometry_file": f"geometries/{r.conformer}-opt.mol", "source": SOURCE}
            for r in sub.itertuples()]
    write(EX / f"cnbpct_{tag}.csv", rows)

# Screening demo: cheap inputs only (GFN2-xTB energies at the DFT geometries, B97-3c dipoles)
DEMO = ["astex_1u1c", "omegacsd_SEFLIY", "astex_1nav", "omegapdb_1wvj", "astex_1hq2", "omegapdb_1is0",
        "omegacsd_CNBPCT", "omegacsd_CEWFUF", "omegacsd_DENBUT", "omegacsd_EHMPYX10", "omegacsd_CIBPEI"]
rows = []
for m in DEMO:
    for r in table[table.molecule == m].sort_values("conformer").itertuples():
        rows.append({"molecule_id": m, "state_id": "neutral_ground", "conformer_id": r.conformer, "charge": 0,
                     "multiplicity": 1, "energy": f"{-r.E_gfn2:.2f}", "energy_unit": "kcal/mol",
                     "energy_kind": "electronic", "temperature_K": "298.15",
                     "energy_protocol": "GFN2-xTB_SP_at_DFT_geometry", "environment": "gas",
                     "standard_state": "not_applicable_E", "property_name": "dipole magnitude",
                     "property_value": f"{r.mu_b973c:.5f}", "property_unit": "D", "property_protocol": "B97-3c",
                     "degeneracy": 1, "geometry_file": "", "source": SOURCE + " (energy = -GFN2 atomization energy)"})
write(EX / "screen_demo.csv", rows)

# CREST-format ensemble for the import path. This is not a CREST run: it is the CNBPCT ensemble above
# written the way CREST writes crest_conformers.xyz (lowest energy first, energy in hartree on the
# comment line), so that `conformerlens.crest` must reproduce the cnbpct_dlpno.csv result exactly.
crest = EX / "crest_format"
crest.mkdir(exist_ok=True)
e = total_energies("ccsdt.txt", mol)
order = sorted(sub.itertuples(), key=lambda r: float(e[r.conformer]))
blocks, props = [], []
for i, r in enumerate(order, 1):
    lines = (EX / "geometries" / f"{r.conformer}-opt.mol").read_text().splitlines()
    na = int(lines[3][:3])
    atoms = [ln.split() for ln in lines[4:4 + na]]
    blocks.append(f"{na:6d}\n        {e[r.conformer]}\n" + "".join(
        f"{a[3]:<2s} {float(a[0]):14.8f} {float(a[1]):14.8f} {float(a[2]):14.8f}\n" for a in atoms))
    props.append({"conformer": i, "value": f"{r.mu_b3lyp:.5f}", "benchmark_id": r.conformer})
(crest / "cnbpct_ensemble.xyz").write_text("".join(blocks), encoding="utf-8", newline="\n")
with open(crest / "dipoles_b3lyp.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, ["conformer", "value", "benchmark_id"], lineterminator="\n")
    w.writeheader()
    w.writerows(props)
print("crest_format/cnbpct_ensemble.xyz", len(blocks), "structures")
