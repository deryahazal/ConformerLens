import argparse
from dataclasses import replace
import math
from pathlib import Path
import sys

from . import __version__
from .core import critical_energy_error, evaluate, leave_one_out, sample_energies, sample_gap, screen
from .inputs import is_dipole, read_csv, read_groups
from .output import write_outputs, write_screen


def weight_model(metadata):
    return "electronic-energy proxy" if metadata["energy_kind"] == "electronic" else "Gibbs equilibrium assumption"


def check_opt_in(kinds, electronic_flag):
    if "electronic" in kinds and not electronic_flag:
        raise ValueError("Electronic energies require --electronic to enable proxy weights.")
    if electronic_flag and "electronic" not in kinds:
        raise ValueError("Use --electronic only with electronic-energy inputs.")


def property_info(metadata):
    return {"name": metadata["property_name"], "unit": metadata["property_unit"],
            "protocol": metadata["property_protocol"], "is_dipole": is_dipole(metadata)}


def check_tolerance(value):
    if value is not None and not (math.isfinite(value) and value >= 0):
        raise ValueError("--tolerance must be finite and nonnegative.")


def run_single(args):
    check_tolerance(args.tolerance)
    rows, group, geoms, original, digest = read_csv(args.csv)
    check_opt_in({group["energy_kind"]}, args.electronic)
    if not math.isfinite(args.shift):
        raise ValueError("--shift must be finite.")
    if len(rows) == 1 and args.shift:
        raise ValueError("A relative shift requires at least two conformers.")
    minimum = min(r.energy for r in rows)
    rows = [replace(r, energy=r.energy-minimum) for r in rows]
    t = group["temperature_K"]
    base = evaluate(rows, t)
    # Default target: the conformer whose energy moves the mean most (largest |d mean / dE|).
    slopes = [abs(d) for d in base["derivative_per_kcal"]]
    target = args.target or rows[max(range(len(rows)), key=slopes.__getitem__)].key
    shifted = evaluate(rows, t, target, args.shift)
    interval = sample_gap(rows, t, target, args.shift, args.sigma, args.draws, args.seed)
    # Robustness of the saved scenario to errors in all relative energies at once.
    scenario_rows = [replace(r, energy=r.energy + (args.shift if r.key == target else 0.0)) for r in rows]
    if len(rows) < 2 and (args.energy_sd or args.gap_scale_sd or args.tolerance is not None):
        raise ValueError("Energy-error robustness needs at least two conformers.")
    ensemble = sample_energies(scenario_rows, t, args.energy_sd, args.gap_scale_sd, args.draws, args.seed,
                               args.tolerance)
    budget = None if args.tolerance is None else critical_energy_error(scenario_rows, t, args.tolerance)
    prop = property_info(group)
    record = {
        "version": __version__, "input_file": args.csv.name, "input_sha256": digest,
        "metadata": group, "weight_model": weight_model(group), "property": prop,
        "observable": f"Boltzmann-weighted mean {prop['name']}, {prop['unit']}", "target": target,
        "shift_kcal": args.shift, "sigma_kcal": args.sigma, "seed": args.seed, "draws": args.draws,
        "baseline": base, "scenario": shifted, "uncertainty": interval,
        "energy_uncertainty": ensemble, "error_budget": budget, "input_rows": original,
        "geometry_sha256": {k: g["sha256"] for k, g in geoms.items()},
    }
    write_outputs(args.out, rows, base, shifted, leave_one_out(rows, t), geoms, record)
    unit = prop["unit"]
    extra = ""
    # the robustness results refer to the saved scenario (input energies plus --shift on the target)
    if budget:
        crit = budget["critical_energy_error_kcal"]
        extra += (f" | scenario: energy error that can move the mean by {args.tolerance:g} {unit}: "
                  + (f"{crit:.3f} kcal/mol" if crit is not None else "none (out of reach)"))
    if ensemble:
        extra += f" | scenario: 90% range under energy noise {ensemble['q05']:.3f} to {ensemble['q95']:.3f} {unit}"
    print(f"{record['weight_model']} | mean {prop['name']}: {base['mean']:.3f} -> "
          f"{shifted['mean']:.3f} {unit} | single-conformer deviation {base['single_conformer_deviation']:.3f} {unit}"
          f"{extra} | {args.out / 'report.html'}")


def run_screen(args):
    if args.target or args.shift or args.sigma or args.energy_sd or args.gap_scale_sd:
        raise ValueError("--target, --shift, --sigma, --energy-sd and --gap-scale-sd apply to a single group, "
                         "not to --screen.")
    check_tolerance(args.tolerance)
    if args.rank_by == "critical" and args.tolerance is None:
        raise ValueError("--rank-by critical needs --tolerance.")
    groups, digest = read_groups(args.csv)
    check_opt_in({g["metadata"]["energy_kind"] for g in groups}, args.electronic)
    props = {(g["metadata"]["property_name"], g["metadata"]["property_unit"]) for g in groups}
    if len(props) > 1:
        raise ValueError("--screen ranks one property in one unit; found: "
                         + "; ".join(f"{n} [{u}]" for n, u in sorted(props)))
    results = []
    for g in groups:
        meta = g["metadata"]
        minimum = min(r.energy for r in g["rows"])
        rows = [replace(r, energy=r.energy - minimum) for r in g["rows"]]
        s = screen(rows, meta["temperature_K"])
        crit = None
        if args.tolerance is not None and len(rows) > 1:
            crit = critical_energy_error(rows, meta["temperature_K"], args.tolerance)["critical_energy_error_kcal"]
        s["critical_energy_error_kcal"] = crit
        s.update(molecule_id=meta["molecule_id"], state_id=meta["state_id"], weight_model=weight_model(meta),
                 energy_protocol=meta["energy_protocol"], property_protocol=meta["property_protocol"],
                 temperature_K=meta["temperature_K"],
                 flagged=None if args.tolerance is None else s["single_conformer_deviation"] > args.tolerance)
        results.append(s)
    if args.rank_by == "critical":
        # most fragile first: smallest critical energy error; out of reach last
        results.sort(key=lambda s: (s["critical_energy_error_kcal"] is None,
                                    s["critical_energy_error_kcal"] or 0.0, -s["single_conformer_deviation"]))
        ranking = "ascending critical energy error (most fragile first; out of reach last)"
    else:
        results.sort(key=lambda s: -s["single_conformer_deviation"])
        ranking = "descending |single minimum-energy conformer - Boltzmann mean|"
    name, unit = props.pop()
    record = {"version": __version__, "input_file": args.csv.name, "input_sha256": digest,
              "property": {"name": name, "unit": unit}, "tolerance": args.tolerance,
              "rank_by": args.rank_by, "ranking": ranking, "groups": results}
    write_screen(args.out, record)
    flagged = sum(bool(s["flagged"]) for s in results)
    top = results[0]
    first = (f"most fragile {top['molecule_id']} (critical energy error "
             + (f"{top['critical_energy_error_kcal']:.3f} kcal/mol)" if top["critical_energy_error_kcal"] is not None
                else "out of reach)")
             if args.rank_by == "critical" else
             f"largest single-conformer deviation {top['single_conformer_deviation']:.3f} {unit} ({top['molecule_id']})")
    print(f"Screened {len(results)} group(s) | "
          + (f"{flagged} with single-conformer deviation above {args.tolerance:g} {unit} | "
             if args.tolerance is not None else "")
          + f"{first} | {args.out / 'screen.html'}")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Explore how conformer selection and relative energies change a Boltzmann-averaged property.")
    parser.add_argument("csv", type=Path, help="Conformer table (one group, or several with --screen).")
    parser.add_argument("-o", "--out", required=True, type=Path, help="New output folder.")
    parser.add_argument("--electronic", action="store_true", help="Enable electronic-energy proxy weights.")
    parser.add_argument("--target", help="Conformer whose relative energy is varied "
                        "(default: the one with the largest |d mean / dE|).")
    parser.add_argument("--shift", type=float, default=0., metavar="KCAL_MOL")
    parser.add_argument("--sigma", type=float, default=0., metavar="KCAL_MOL",
                        help="SD of one Gaussian offset on the target relative to all others.")
    parser.add_argument("--draws", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--energy-sd", type=float, default=0., metavar="KCAL_MOL",
                        help="SD of independent Gaussian errors added to every conformer energy (Monte Carlo).")
    parser.add_argument("--gap-scale-sd", type=float, default=0., metavar="SD",
                        help="Log-SD of one factor that rescales all relative energies together (Monte Carlo), "
                             "e.g. 0.2 for gaps systematically off by about 20%%.")
    parser.add_argument("--screen", action="store_true",
                        help="Rank every molecule_id/state_id group (see --rank-by).")
    parser.add_argument("--rank-by", choices=["deviation", "critical"], default="deviation",
                        help="With --screen: rank by the single-conformer deviation (default) or by the critical "
                             "energy error, most fragile first (needs --tolerance; the better screen in the "
                             "benchmark).")
    parser.add_argument("--tolerance", type=float, metavar="VALUE",
                        help="Largest acceptable change of the mean, in the property unit. Reports the smallest "
                             "per-conformer energy error that can cause it; with --screen, also flags groups.")
    parser.add_argument("--version", action="version", version=__version__)
    args = parser.parse_args(argv)
    try:
        if args.rank_by != "deviation" and not args.screen:
            raise ValueError("--rank-by applies to --screen only.")
        (run_screen if args.screen else run_single)(args)
    except (ValueError, OSError, OverflowError) as exc:
        print(f"ConformerLens: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
