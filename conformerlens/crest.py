"""Turn a CREST ensemble or a set of xtb results into a ConformerLens input folder.

    python -m conformerlens.crest crest_conformers.xyz --properties dipoles.csv \\
        --molecule-id my_molecule --property-protocol "B97-3c" -o my_molecule_lens

    python -m conformerlens.crest "conf_*/xtbopt.xyz" --xtb-dipoles "conf_*/xtb.out" \\
        --molecule-id my_molecule -o my_molecule_lens

Structures: one or more XYZ files (crest_conformers.xyz, xtbopt.xyz, ...). A file may hold several
structures. Each comment line must carry the energy, either as its first word (CREST) or after
"energy:" (xtb). Quoted wildcard patterns are expanded here, in natural order (conf_2 before conf_10).

Property values: either a CSV with the columns `conformer` and `value` (`conformer` is the 1-based
position or the generated ID conf001, ...), or xtb output files whose "molecular dipole" block gives the
total dipole in debye, one file per structure in the same order.
"""

import argparse
import csv
import glob
import hashlib
import io
from itertools import combinations
import math
from pathlib import Path
import re
import sys

from . import __version__
from .inputs import COLUMNS_OUT, TO_KCAL, number, parse_xyz_block, read_groups
from .output import new_folder

XTB_ENERGY = re.compile(r"\benergy:\s*(\S+)", re.IGNORECASE)


def natural_key(path):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", str(path))]


def expand(patterns):
    """Expand quoted wildcards (PowerShell and cmd do not) in natural order; keep plain paths as given."""
    paths = []
    for p in patterns:
        if any(ch in p for ch in "*?["):
            hits = sorted(glob.glob(p), key=natural_key)
            if not hits:
                raise ValueError(f"No file matches {p!r}.")
            paths += [Path(h) for h in hits]
        else:
            paths.append(Path(p))
    return paths


def energy_from_comment(comment, label):
    match = XTB_ENERGY.search(comment)
    token = match.group(1) if match else (comment.split() or [""])[0]
    if not token:
        raise ValueError(f"No energy on the comment line of {label}.")
    try:
        return token, number(token, "energy")
    except ValueError:
        raise ValueError(f"No energy on the comment line of {label}: {comment.strip()!r}") from None


def read_ensemble(paths, energy_unit="hartree"):
    """All structures of one or more XYZ files, in order. Returns (structures, sha256 per file)."""
    if energy_unit not in TO_KCAL:
        raise ValueError(f"Unsupported energy unit: {energy_unit}")
    paths = [paths] if isinstance(paths, (str, Path)) else list(paths)
    structures, digests = [], {}
    for path in map(Path, paths):
        data = path.read_bytes()
        digests[str(path)] = hashlib.sha256(data).hexdigest()
        lines = data.decode("utf-8-sig").splitlines()
        i, k = 0, 0
        while i < len(lines):
            if not lines[i].strip():
                i += 1
                continue
            k += 1
            label = f"{path.name}, structure {k} (line {i + 1})"
            atoms, comment = parse_xyz_block(lines[i:], label)
            text, energy = energy_from_comment(comment, label)
            structures.append({"atoms": atoms, "energy_text": text, "energy": energy, "origin": f"{path.name}#{k}",
                               "block": "\n".join(lines[i:i + len(atoms) + 2]) + "\n"})
            i += len(atoms) + 2
    if not structures:
        raise ValueError("The structure file(s) contain no structures.")
    first = [a[0] for a in structures[0]["atoms"]]
    for n, s in enumerate(structures[1:], 2):
        if [a[0] for a in s["atoms"]] != first:
            raise ValueError(f"Structure {n} ({s['origin']}) has a different atom list from structure 1; "
                             "one ensemble must hold conformers of a single molecule.")
    return structures, digests


DUP_ENERGY_KCAL = 0.05   # CREST's default energy threshold for identical conformers
DUP_DISTANCE = 0.125     # largest change of any interatomic distance, angstrom
PATTERN_DISTANCE = 0.05  # largest change of the sorted distance list for "same pattern" notices
MIN_VOLUME = 0.5         # cubic angstrom; smaller signed volumes cannot tell the handedness


def _volume(atoms, q):
    p0, p1, p2, p3 = (atoms[i][1:] for i in q)
    a, b, c = ([p[k] - p0[k] for k in range(3)] for p in (p1, p2, p3))
    return a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])


def handedness_probe(atoms):
    """The atom quadruple (among the first 12 atoms) with the largest |signed volume|, or None if all are flat."""
    n = min(len(atoms), 12)
    best = max(combinations(range(n), 4), key=lambda q: abs(_volume(atoms, q)), default=None)
    return best if best and abs(_volume(atoms, best)) >= MIN_VOLUME else None


def _groups(pairs, size):
    parent = list(range(size))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in pairs:
        parent[root(j)] = root(i)
    out = {}
    for i in range(size):
        out.setdefault(root(i), []).append(i)
    return [sorted(g) for g in out.values() if len(g) > 1]


def duplicate_clusters(structures, energy_unit):
    """Two kinds of groups among structures whose energies differ by at most DUP_ENERGY_KCAL.

    `duplicates`: same atom numbering, every interatomic distance within DUP_DISTANCE and the same
    handedness, i.e. the same minimum found more than once. Safe to keep only one.
    `same_pattern`: the sorted distance lists agree but the structures are not duplicates. These are the
    same conformer with permuted atoms (e.g. a rotated methyl group) or mirror-image conformers (e.g.
    gauche+/gauche-), which are distinct minima. Only reported; the user decides.
    Groups list indices in energy order (lowest first).
    """
    scale = TO_KCAL[energy_unit]
    order = sorted(range(len(structures)), key=lambda i: structures[i]["energy"])
    ordered, flat = {}, {}

    def dist(i):
        if i not in ordered:
            xyz = [a[1:] for a in structures[i]["atoms"]]
            ordered[i] = [math.dist(xyz[a], xyz[b]) for a in range(len(xyz)) for b in range(a + 1, len(xyz))]
            flat[i] = sorted(ordered[i])
        return ordered[i]

    def within_energy(i, j):
        return abs(structures[j]["energy"] - structures[i]["energy"]) * scale <= DUP_ENERGY_KCAL

    def is_duplicate(rep, j):
        if max(abs(a - b) for a, b in zip(dist(rep), dist(j), strict=True)) > DUP_DISTANCE:
            return False
        probe = probes[rep]
        return probe is None or \
            (_volume(structures[rep]["atoms"], probe) > 0) == (_volume(structures[j]["atoms"], probe) > 0)

    # Every member must match its group's lowest-energy representative directly; no chaining through
    # intermediate structures, so dropping members never removes a structure unlike the one that is kept.
    reps, members, probes = [], {}, {}
    for j in order:
        home = next((i for i in reversed(reps) if within_energy(i, j) and is_duplicate(i, j)), None)
        if home is None:
            reps.append(j)
            members[j] = [j]
            probes[j] = handedness_probe(structures[j]["atoms"])
        else:
            members[home].append(j)
    duplicates = [members[r] for r in reps if len(members[r]) > 1]
    # "same pattern" is reported between kept representatives only
    pattern = [(i, j) for n, i in enumerate(reps) for j in reps[n + 1:]
               if within_energy(i, j) and dist(i) is not None and dist(j) is not None
               and max(abs(a - b) for a, b in zip(flat[i], flat[j], strict=True)) <= PATTERN_DISTANCE]
    by_energy = {i: k for k, i in enumerate(order)}
    same_pattern = [sorted(g, key=by_energy.get) for g in _groups(pattern, len(structures))]
    return duplicates, same_pattern


def conformer_ids(count):
    width = max(3, len(str(count)))
    return [f"conf{i:0{width}d}" for i in range(1, count + 1)]


def read_properties(path, ids):
    """Map every conformer ID to one finite value; positions (1-based) and IDs are both accepted."""
    text = path.read_bytes().decode("utf-8-sig")
    reader = csv.DictReader(io.StringIO(text, newline=""))
    if not {"conformer", "value"} <= set(reader.fieldnames or []):
        raise ValueError(f"{path.name} needs the columns 'conformer' and 'value'.")
    values = {}
    for line, row in enumerate(reader, 2):
        key = (row["conformer"] or "").strip()
        if key.isdigit() and 1 <= int(key) <= len(ids):
            key = ids[int(key) - 1]
        if key not in ids:
            raise ValueError(f"{path.name} row {line}: unknown conformer {row['conformer']!r} "
                             f"(use 1..{len(ids)} or {ids[0]}..{ids[-1]}).")
        if key in values:
            raise ValueError(f"{path.name} row {line}: conformer {key} appears twice.")
        values[key] = number((row["value"] or "").strip(), f"value of {key}")
    missing = [k for k in ids if k not in values]
    if missing:
        shown = ", ".join(missing[:5]) + (" ..." if len(missing) > 5 else "")
        raise ValueError(f"{path.name} has no value for {len(missing)} conformer(s): {shown}. "
                         "Every conformer needs a property value; remove structures you do not want to include.")
    return values


def read_xtb_dipole(path):
    """Total dipole (debye) of the last "molecular dipole" block of an xtb output, and the xtb version."""
    lines = Path(path).read_bytes().decode("utf-8", errors="replace").splitlines()
    version = next((m.group(1) for ln in lines if (m := re.search(r"xtb version\s+(\S+)", ln))), "unknown")
    starts = [i for i, ln in enumerate(lines) if ln.strip().lower() == "molecular dipole:"]
    if not starts:
        raise ValueError(f"{Path(path).name}: no 'molecular dipole:' block (did the xtb run finish?).")
    block = lines[starts[-1] + 1:starts[-1] + 5]
    if not block or "tot (debye)" not in block[0].lower():
        raise ValueError(f"{Path(path).name}: unexpected layout after 'molecular dipole:'.")
    full = next((ln.split() for ln in block if ln.strip().lower().startswith("full:")), None)
    if not full or len(full) != 5:
        raise ValueError(f"{Path(path).name}: no 'full:' line with x, y, z and total in the dipole block.")
    return number(full[4], f"dipole in {Path(path).name}"), version


def check_arguments(args):
    """Reject impossible option combinations before any file is read."""
    dipole = "dipole" in args.property_name.lower() or args.property_unit.lower() in {"d", "debye"}
    if dipole and args.charge != 0:
        raise ValueError("--charge must be 0 for dipole magnitudes, which depend on the coordinate origin for ions.")
    if args.multiplicity < 1:
        raise ValueError("--multiplicity must be 1 or larger.")
    if not (math.isfinite(args.temperature) and 0.01 <= args.temperature <= 100000):
        raise ValueError("--temperature must be between 0.01 and 100000 K.")
    if args.energy_kind == "gibbs" and not args.standard_state:
        raise ValueError("Gibbs energies need --standard-state (for example '1 M' or '1 bar').")
    if args.properties and not args.property_protocol:
        raise ValueError("--property-protocol is required with --properties.")


def convert(args):
    check_arguments(args)
    structures, digests = read_ensemble(expand(args.structures), args.energy_unit)
    ids = conformer_ids(len(structures))
    origins = [s["origin"] for s in structures]
    if args.properties:
        values = read_properties(args.properties, ids)
        protocol = args.property_protocol
        if not protocol:
            raise ValueError("--property-protocol is required with --properties.")
    else:
        outputs = expand(args.xtb_dipoles)
        if len(outputs) != len(structures):
            raise ValueError(f"{len(outputs)} xtb output(s) for {len(structures)} structure(s); "
                             "give exactly one output per structure, in the same order.")
        if args.property_name != "dipole magnitude" or args.property_unit != "D":
            raise ValueError("--xtb-dipoles reads dipole magnitudes in D; leave --property-name/--property-unit at "
                             "their defaults.")
        read = [read_xtb_dipole(p) for p in outputs]
        versions = sorted({v for _, v in read})
        if len(versions) > 1:
            raise ValueError("The xtb outputs come from different xtb versions: " + ", ".join(versions))
        values = {cid: v for cid, (v, _) in zip(ids, read, strict=True)}
        protocol = args.property_protocol or f"xtb {versions[0]} (method as run)"
        origins = [f"{o} + {p.name}@{p.parent.name}" for o, p in zip(origins, outputs, strict=True)]
    if args.energy_kind == "gibbs" and not args.standard_state:
        raise ValueError("Gibbs energies need --standard-state (for example '1 M' or '1 bar').")
    if not math.isfinite(args.temperature):
        raise ValueError("--temperature must be finite.")
    standard_state = args.standard_state or "not_applicable_E"
    duplicates, same_pattern = duplicate_clusters(structures, args.energy_unit)
    dropped = {i for c in duplicates for i in c[1:]} if args.drop_duplicates else set()
    notes = []
    if duplicates:
        what = "only the first (lowest energy) of each kept" if args.drop_duplicates else \
            "all kept; --drop-duplicates keeps one per group"
        notes.append(f"Duplicates: same atom numbering, energy within {DUP_ENERGY_KCAL} kcal/mol, every interatomic "
                     f"distance within {DUP_DISTANCE} A, same handedness ({what}):")
        notes += ["  " + " = ".join(ids[i] for i in c) for c in duplicates]
    if same_pattern:
        notes.append("Same energy and distance pattern but different atom numbering or mirror images (never merged): "
                     "permuted copies of one conformer, e.g. rotated methyl groups, or distinct mirror-image "
                     "conformers such as gauche+/gauche-. Decide whether they should count once:")
        notes += ["  " + " ~ ".join(ids[i] for i in c) for c in same_pattern]
    if notes:
        print("\n".join(notes), file=sys.stderr)
    with new_folder(args.out) as tmp:
        (tmp / "geometries").mkdir()
        rows = []
        for n, (cid, s, origin) in enumerate(zip(ids, structures, origins, strict=True)):
            if n in dropped:
                continue
            (tmp / "geometries" / f"{cid}.xyz").write_text(s["block"], encoding="utf-8", newline="\n")
            rows.append({
                "molecule_id": args.molecule_id, "state_id": args.state_id, "conformer_id": cid,
                "charge": args.charge, "multiplicity": args.multiplicity, "energy": s["energy_text"],
                "energy_unit": args.energy_unit, "energy_kind": args.energy_kind, "temperature_K": args.temperature,
                "energy_protocol": args.energy_protocol, "environment": args.environment,
                "standard_state": standard_state, "property_name": args.property_name,
                "property_value": repr(values[cid]), "property_unit": args.property_unit,
                "property_protocol": protocol, "degeneracy": 1,
                "geometry_file": f"geometries/{cid}.xyz", "source": origin})
        with (tmp / "conformers.csv").open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, COLUMNS_OUT, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        text = "".join(f"{d}  {p}\n" for p, d in digests.items()) + ("\n" + "\n".join(notes) + "\n" if notes else "")
        (tmp / "sources.txt").write_text(text, encoding="utf-8")
        read_groups(tmp / "conformers.csv")  # the result must pass the normal reader before it is published
    return len(rows)


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m conformerlens.crest",
                                description="Convert a CREST ensemble or xtb results into a ConformerLens folder.")
    p.add_argument("structures", nargs="+",
                   help="XYZ file(s) or quoted patterns, e.g. crest_conformers.xyz or \"conf_*/xtbopt.xyz\".")
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--properties", type=Path,
                        help="CSV with columns conformer (1-based position or confNNN) and value.")
    source.add_argument("--xtb-dipoles", nargs="+", metavar="OUTPUT",
                        help="xtb output file(s) or quoted patterns, one per structure, in the same order.")
    p.add_argument("--molecule-id", required=True)
    p.add_argument("--state-id", default="ground")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--multiplicity", type=int, default=1)
    p.add_argument("--energy-unit", default="hartree", choices=sorted(TO_KCAL))
    p.add_argument("--energy-kind", default="electronic", choices=["electronic", "gibbs"])
    p.add_argument("--energy-protocol", default="CREST_GFN2-xTB",
                   help="Method, basis/solvation and corrections behind the energies (default: CREST_GFN2-xTB).")
    p.add_argument("--environment", default="gas", help="Phase or solvent model, e.g. gas or ALPB(water).")
    p.add_argument("--standard-state", help="Required with --energy-kind gibbs.")
    p.add_argument("--temperature", type=float, default=298.15)
    p.add_argument("--property-name", default="dipole magnitude")
    p.add_argument("--property-unit", default="D")
    p.add_argument("--property-protocol",
                   help="Method used for the property values (required with --properties; "
                        "defaults to the xtb version with --xtb-dipoles).")
    p.add_argument("--drop-duplicates", action="store_true",
                   help="Keep only the lowest-energy structure of each group of likely duplicates.")
    p.add_argument("-o", "--out", type=Path, required=True, help="New output folder.")
    p.add_argument("--version", action="version", version=__version__)
    args = p.parse_args(argv)
    try:
        n = convert(args)
    except (ValueError, OSError) as exc:
        print(f"ConformerLens import: {exc}", file=sys.stderr)
        return 2
    flag = " --electronic" if args.energy_kind == "electronic" else ""
    print(f"{n} conformers -> {args.out / 'conformers.csv'}\n"
          f"Next: python -m conformerlens \"{args.out / 'conformers.csv'}\"{flag} -o <new folder>")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
