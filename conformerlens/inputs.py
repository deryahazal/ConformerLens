"""Read a deliberately small, explicit CSV schema and optional V2000 geometries."""

import csv
import hashlib
import io
import math
from pathlib import Path

from .core import Conformer

BASE = ("molecule_id", "state_id", "conformer_id", "charge", "multiplicity", "energy", "energy_unit",
        "energy_kind", "temperature_K", "energy_protocol", "environment", "standard_state")
PROPERTY = ("property_name", "property_value", "property_unit", "property_protocol")
LEGACY = ("dipole_D", "dipole_protocol")  # v0.1 schema, read as a dipole magnitude in debye
GROUP = ("molecule_id", "state_id", "energy_kind", "energy_protocol", "environment", "standard_state",
         "temperature_K", "charge", "multiplicity", "property_name", "property_unit", "property_protocol")
COLUMNS_OUT = BASE + PROPERTY + ("degeneracy", "geometry_file", "source")  # column order for files we write
TO_KCAL = {"kcal/mol": 1., "kJ/mol": 1 / 4.184, "hartree": 627.5094740631}
LIMIT = 1000          # conformers per group
TOTAL_LIMIT = 200000  # rows per file


def number(value, label):
    try:
        n = float(value)
    except (ValueError, TypeError):
        raise ValueError(f"Invalid numeric value for {label}: {value!r}") from None
    if not math.isfinite(n):
        raise ValueError(f"{label} must be finite.")
    return n


def integer(value, label):
    try:
        return int(value)
    except (ValueError, TypeError):
        raise ValueError(f"Invalid integer for {label}: {value!r}") from None


def is_dipole(group):
    """A dipole magnitude depends on the coordinate origin for charged species."""
    return "dipole" in group["property_name"].lower() or group["property_unit"].lower() in {"d", "debye"}


def molfile(path):
    data = path.read_bytes()
    lines = data.decode("utf-8-sig").splitlines()
    try:
        if "V2000" not in lines[3]:
            raise ValueError
        na, nb = int(lines[3][:3]), int(lines[3][3:6])
        if not 1 <= na <= 999 or not 0 <= nb <= 999:
            raise ValueError
        atoms, bonds = [], []
        for line in lines[4:4+na]:
            fields = line.split()
            atoms.append([fields[3], *[number(n, "coordinate") for n in fields[:3]]])
        for line in lines[4+na:4+na+nb]:
            a, b, order = int(line[:3])-1, int(line[3:6])-1, int(line[6:9])
            if not (0 <= a < na and 0 <= b < na and a != b and 1 <= order <= 4):
                raise ValueError
            bonds.append([a, b, order])
        if len(atoms) != na or len(bonds) != nb:
            raise ValueError
    except (IndexError, ValueError):
        raise ValueError(f"Malformed or unsupported V2000 geometry: {path.name}") from None
    return {"atoms": atoms, "bonds": bonds, "sha256": hashlib.sha256(data).hexdigest()}


# Single-bond covalent radii in angstrom (Cordero et al., Dalton Trans. 2008); others default to 1.5.
COVALENT_RADIUS = {"H": .31, "B": .84, "C": .76, "N": .71, "O": .66, "F": .57, "Si": 1.11, "P": 1.07,
                   "S": 1.05, "Cl": 1.02, "Se": 1.20, "Br": 1.20, "I": 1.39}
BOND_FACTOR = 1.2


def infer_bonds(atoms):
    """Display-only connectivity: atoms closer than 1.2 x the sum of covalent radii (bond order 1)."""
    radius = [COVALENT_RADIUS.get(a[0], 1.5) for a in atoms]
    bonds = []
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            d2 = sum((atoms[i][k] - atoms[j][k]) ** 2 for k in (1, 2, 3))
            if d2 < (BOND_FACTOR * (radius[i] + radius[j])) ** 2:
                bonds.append([i, j, 1])
    return bonds


def parse_xyz_block(lines, label):
    """One XYZ structure: atom count, comment, atom lines. Returns (atoms, comment)."""
    try:
        na = int(lines[0].strip())
        if not 1 <= na <= 999 or len(lines) < na + 2:
            raise ValueError
        atoms = []
        for line in lines[2:2+na]:
            fields = line.split()
            symbol = fields[0]
            if not symbol.isalpha():
                raise ValueError
            atoms.append([symbol.capitalize(), *[number(n, "coordinate") for n in fields[1:4]]])
            if len(fields) < 4:
                raise ValueError
    except (IndexError, ValueError):
        raise ValueError(f"Malformed XYZ structure: {label}") from None
    return atoms, lines[1]


def xyzfile(path):
    data = path.read_bytes()
    lines = data.decode("utf-8-sig").splitlines()
    atoms, _ = parse_xyz_block(lines, path.name)
    if any(line.strip() for line in lines[len(atoms) + 2:]):
        raise ValueError(f"{path.name} holds more than one structure; split it into one file per conformer.")
    return {"atoms": atoms, "bonds": infer_bonds(atoms), "bonds_inferred": True,
            "sha256": hashlib.sha256(data).hexdigest()}


def _header(names):
    if len(names) != len(set(names)):
        raise ValueError("Repeated column names.")
    has_new, has_old = set(PROPERTY) <= set(names), set(LEGACY) <= set(names)
    if has_old and set(PROPERTY) & set(names):
        raise ValueError("Use either the property_* columns or the older dipole_D/dipole_protocol columns, not both.")
    missing = set(BASE) - set(names)
    if not (has_new or has_old):
        missing |= set(PROPERTY) - set(names)
    if missing:
        raise ValueError("Missing column names: " + ", ".join(sorted(missing)))
    return has_old


def _row(fields, legacy):
    if legacy:
        fields.update(property_name="dipole magnitude", property_value=fields["dipole_D"],
                      property_unit="D", property_protocol=fields["dipole_protocol"])
    if any(not fields[col] for col in BASE + PROPERTY):
        raise ValueError("A required cell is empty.")
    same = {k: fields[k] for k in GROUP}
    same["temperature_K"] = number(same["temperature_K"], "temperature_K")
    if not 0.01 <= same["temperature_K"] <= 100000:
        raise ValueError("temperature_K must be between 0.01 and 100000 K.")
    same["charge"] = integer(same["charge"], "charge")
    same["multiplicity"] = integer(same["multiplicity"], "multiplicity")
    if same["multiplicity"] < 1:
        raise ValueError("A positive multiplicity is required.")
    if same["energy_kind"] not in {"gibbs", "electronic"}:
        raise ValueError("Choose gibbs or electronic for energy_kind.")
    value = number(fields["property_value"], "property_value")
    if is_dipole(same):
        if same["charge"] != 0:
            raise ValueError("Dipole magnitudes require a neutral species (charge 0).")
        if value < 0:
            raise ValueError("A dipole magnitude cannot be negative.")
    unit = fields["energy_unit"]
    if unit not in TO_KCAL:
        raise ValueError(f"Unsupported energy unit: {unit}")
    energy = number(fields["energy"], "energy") * TO_KCAL[unit]
    g = integer(fields.get("degeneracy") or "1", "degeneracy")
    if not 1 <= g <= 1000000000 or not math.isfinite(energy):
        raise ValueError("Invalid energy or degeneracy.")
    if g > 1 and not fields.get("degeneracy_note"):
        raise ValueError("Provide degeneracy_note for multiplicity of conformers above one.")
    return same, Conformer(fields["conformer_id"], energy, value, g)


def read_groups(path):
    """All compatible groups in the file, keyed by (molecule_id, state_id), in file order."""
    data = path.read_bytes()
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""))
    legacy = _header(reader.fieldnames or [])
    groups = {}
    total = 0
    for line, raw in enumerate(reader, 2):
        try:
            if None in raw:
                raise ValueError("Too many cells for the header.")
            fields = {k: (v or "").strip() for k, v in raw.items()}
            same, conformer = _row(fields, legacy)
            key = (same["molecule_id"], same["state_id"])
            group = groups.setdefault(key, {"metadata": same, "rows": [], "geometries": {}, "input_rows": []})
            different = [k for k in GROUP if same[k] != group["metadata"][k]]
            if different:
                raise ValueError("Incompatible rows: " + ", ".join(different))
            if any(r.key == conformer.key for r in group["rows"]):
                raise ValueError(f"Duplicate conformer_id: {conformer.key}")
            if len(group["rows"]) >= LIMIT:
                raise ValueError(f"At most {LIMIT} conformers per group.")
            total += 1
            if total > TOTAL_LIMIT:
                raise ValueError(f"At most {TOTAL_LIMIT} rows per file.")
            ref = fields.get("geometry_file")
            if ref:
                parent = path.resolve().parent
                geom = (parent / ref).resolve()
                suffix = geom.suffix.lower()
                if not geom.is_relative_to(parent) or Path(ref).is_absolute() or suffix not in (".mol", ".xyz"):
                    raise ValueError("geometry_file must be a relative .mol or .xyz path inside the CSV folder.")
                group["geometries"][conformer.key] = (molfile if suffix == ".mol" else xyzfile)(geom)
            group["rows"].append(conformer)
            group["input_rows"].append(fields)
        except (ValueError, OSError) as exc:
            raise ValueError(f"CSV row {line}: {exc}") from exc
    if not groups:
        raise ValueError("The CSV contains no conformers.")
    return list(groups.values()), hashlib.sha256(data).hexdigest()


def read_csv(path):
    """Exactly one group: (rows, metadata, geometries, input_rows, sha256)."""
    groups, digest = read_groups(path)
    if len(groups) > 1:
        raise ValueError(f"The CSV holds {len(groups)} molecule_id/state_id groups. "
                         "Use --screen to rank several groups, or split the file.")
    g = groups[0]
    return g["rows"], g["metadata"], g["geometries"], g["input_rows"], digest
