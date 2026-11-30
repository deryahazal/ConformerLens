"""Build one conformer-level table from the Folmsbee-Hutchison conformer benchmark.

Usage:  py -3.13 -I benchmark/build_table.py <upstream_dir> <out_dir>

Energies come from data-final.csv (keyed by molecule + geometry file).
Dipole files carry only the molecule name, so each dipole line is assigned
to a conformer by its position among the lines of the matching energy file.
A molecule is mapped for a method only when both files list the same number
of conformers for it. Every mapping is then checked against B3LYP dipoles and
the B3LYP mapping is checked against an independent geometry-based proxy
(see validate_mapping.py).
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

UP = Path(sys.argv[1])
OUT = Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)

# Energy columns in data-final.csv and their stability convention.
# +1: larger value = more stable (atomization energies); -1: smaller = more stable.
ENERGY = {
    "dlpno": +1, "mp2": +1, "wb97": +1, "b973c": +1, "pbe": +1, "pbeSVP": +1,
    "pbeh3c": +1, "b3lypTZ": +1, "b3lypSVP": +1, "gfn0": +1, "gfn1": +1, "gfn2": +1,
    "pm7E": +1, "pm7HOF": -1, "mmff": -1, "uff": -1, "gaff": -1,
    "ani1x": +1, "ani1cc": +1, "ani2": +1,
}
# dipole file -> energy file whose line order it follows
DIPOLE = {
    "b3lyp": ("b3lyp-tz-dipole.txt", "b3lyp-tz.txt"),
    "pbe": ("pbe-tz-dipole.txt", "pbe.txt"),
    "wb97x": ("wb97x-tz-dipole.txt", "wb97xd.txt"),
    "b973c": ("b973c-dipole.txt", "b97-3c.txt"),
    "pbeh3c": ("pbeh3c-dipole.txt", "pbeh-3c.txt"),
    "mp2": ("mp2-dipole.txt", "mp2.txt"),
    "dlpno": ("dlpno-dipole.txt", "ccsdt.txt"),
}


def number(text):
    try:
        v = float(text)
    except ValueError:
        return None
    return v if v == v else None  # drop NaN


neutral = {p.name for p in (UP / "geometries" / "Neutral_jobs").iterdir() if p.is_dir()}

energies = {}
with open(UP / "data-final.csv", newline="") as f:
    for row in csv.DictReader(f):
        cid = row["geom"].split("-")[0]
        energies[(row["name"], cid)] = (int(row["natoms"]), {k: number(row[k]) for k in ENERGY})

dipoles = defaultdict(dict)
report = []
for method, (dfile, efile) in DIPOLE.items():
    order = defaultdict(list)
    for line in open(UP / "energies" / efile):
        p = line.split()
        if len(p) == 7:
            order[p[0]].append(p[1].split("-")[0])
    # The upstream files were written by a shell loop that prints "<dir> " and then
    # greps the dipole. A job without a dipole leaves its "<dir> " prefix on the
    # next line, so every directory token is one conformer slot and only the last
    # slot on a line receives the value. Tokens that are not molecule folders are ignored.
    values = defaultdict(list)
    for line in open(UP / "dipoles" / dfile):
        tokens = line.split()
        has_value = "Magnitude" in tokens
        slots = [t.split("/")[1] for t in (tokens[:tokens.index("Magnitude")] if has_value else tokens)
                 if t.count("/") == 1 and (UP / "geometries" / t).is_dir()]
        for i, mol in enumerate(slots):
            last = i == len(slots) - 1
            values[mol].append(float(tokens[-1]) if (last and has_value) else None)
    mapped = skipped = 0
    for mol, vals in values.items():
        if len(vals) == len(order.get(mol, [])):
            for cid, v in zip(order[mol], vals, strict=True):
                if v is not None:
                    dipoles[(mol, cid)][method] = v
            mapped += 1
        else:
            skipped += 1
    report.append(f"{method}: {mapped} molecules mapped, {skipped} skipped (count mismatch)")

cols = ["molecule", "conformer", "neutral", "natoms"] + [f"E_{k}" for k in ENERGY] + [f"mu_{k}" for k in DIPOLE]
n = 0
with open(OUT / "conformers.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(cols)
    for (mol, cid), (natoms, e) in sorted(energies.items()):
        d = dipoles.get((mol, cid), {})
        w.writerow([mol, cid, int(mol in neutral), natoms]
                   + ["" if e[k] is None else ENERGY[k] * e[k] for k in ENERGY]
                   + ["" if d.get(k) is None else d[k] for k in DIPOLE])
        n += 1
report.append(f"{n} conformers written; energies stored with sign so that larger = more stable")
(OUT / "build_report.txt").write_text("\n".join(report) + "\n")
print("\n".join(report))
