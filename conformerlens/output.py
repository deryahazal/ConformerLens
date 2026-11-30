"""Publish a complete analysis into a new output directory."""

from contextlib import contextmanager
import csv
from dataclasses import asdict
from html import escape
from importlib.resources import files
import json
from pathlib import Path
import shutil
from tempfile import mkdtemp


@contextmanager
def new_folder(out):
    """Yield a temporary folder that becomes `out` only if everything inside was written."""
    out = Path(out)
    if out.exists():
        raise ValueError(f"Output already exists: {out}. Choose a new folder.")
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(mkdtemp(prefix=".conformerlens-", dir=out.parent))
    try:
        yield tmp
        # The target must be new. A simultaneous successful run has a non-empty destination.
        tmp.rename(out)
    finally:
        if tmp.exists():
            shutil.rmtree(tmp)


def write_outputs(out, rows, baseline, shifted, omitted, geoms, record):
    with new_folder(out) as tmp:
        with (tmp / "conformer_weights.csv").open("w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(["conformer_id", "property_value", "degeneracy", "baseline_rel_kcal",
                             "scenario_rel_kcal", "baseline_weight", "scenario_weight",
                             "scenario_derivative_per_kcal", "baseline_leave_one_out_mean",
                             "scenario_prob_lowest_under_energy_noise"])
            lowest = (record.get("energy_uncertainty") or {}).get("prob_lowest", {})
            for i, row in enumerate(rows):
                writer.writerow([row.key, row.value, row.degeneracy, baseline["relative_kcal"][i],
                                 shifted["relative_kcal"][i], baseline["weights"][i],
                                 shifted["weights"][i], shifted["derivative_per_kcal"][i], omitted[i],
                                 lowest.get(row.key, "")])
        (tmp / "scenario.json").write_text(json.dumps(record, ensure_ascii=False, indent=2,
                                                       allow_nan=False), encoding="utf-8")
        view = {"rows": [asdict(r) for r in rows], "base": baseline, "shifted": shifted,
                "omitted": omitted, "geometries": geoms, "run": record}
        packed = json.dumps(view, ensure_ascii=False, allow_nan=False).replace("<", "\\u003c")
        page = files("conformerlens").joinpath("report.html").read_text(encoding="utf-8")
        (tmp / "report.html").write_text(page.replace("__DATA__", packed), encoding="utf-8")


SCREEN_COLUMNS = ["rank", "molecule_id", "state_id", "conformers", "mean", "rms", "minimum_ids", "minimum_value",
                  "single_conformer_deviation", "flagged", "critical_energy_error_kcal", "value_range", "largest_weight",
                  "max_abs_derivative_per_kcal", "most_sensitive_id", "weight_model", "temperature_K",
                  "energy_protocol", "property_protocol"]


def _cell(value):
    if isinstance(value, list):
        return " ".join(value)
    if value is None:
        return ""
    return value


def write_screen(out, record):
    unit = record["property"]["unit"]
    with new_folder(out) as tmp:
        with (tmp / "screen.csv").open("w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(SCREEN_COLUMNS)
            for rank, s in enumerate(record["groups"], 1):
                writer.writerow([rank] + [_cell(s[c]) for c in SCREEN_COLUMNS[1:]])
        (tmp / "screen.json").write_text(json.dumps(record, ensure_ascii=False, indent=2, allow_nan=False),
                                         encoding="utf-8")
        tol = record["tolerance"]
        head = ["#", "Molecule / state", "Conformers", f"Boltzmann mean ({unit})",
                f"Minimum-energy conformer ({unit})", f"Single − mean ({unit})", "Largest weight",
                f"Steepest slope ({unit} per kcal/mol)"]
        if tol is not None:
            head.append(f"Energy error to move mean by {tol:g} {unit} (kcal/mol)")
        body = []
        for rank, s in enumerate(record["groups"], 1):
            mark = ' class="flag"' if s["flagged"] else ""
            cells = [str(rank), f"{s['molecule_id']} · {s['state_id']}", str(s["conformers"]), f"{s['mean']:.3f}",
                     f"{', '.join(s['minimum_ids'])} = {s['minimum_value']:.3f}",
                     f"{s['single_conformer_deviation']:.3f}", f"{100 * s['largest_weight']:.1f}%",
                     f"{s['max_abs_derivative_per_kcal']:.3f} ({s['most_sensitive_id']})"]
            if tol is not None:
                crit = s["critical_energy_error_kcal"]
                cells.append("out of reach" if crit is None else f"{crit:.3f}")
            body.append(f"<tr{mark}>" + "".join(f"<td>{escape(c)}</td>" for c in cells) + "</tr>")
        flag_note = (f"Rows marked ⚑ exceed the tolerance of {tol:g} {escape(unit)}." if tol is not None
                     else "No tolerance was set, so no rows are flagged.")
        page = SCREEN_PAGE.format(
            title=escape(f"{record['property']['name']} · {len(record['groups'])} groups"),
            source=escape(f"{record['input_file']} · SHA-256 {record['input_sha256'][:12]}… · "
                          f"ConformerLens {record['version']}"),
            flag_note=flag_note, head="".join(f"<th>{escape(h)}</th>" for h in head), body="\n".join(body))
        (tmp / "screen.html").write_text(page, encoding="utf-8")


SCREEN_PAGE = """<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>ConformerLens · Screen</title><style>
body{{margin:0;background:#f1f5f3;color:#182d36;font:15px/1.5 Inter,"Segoe UI",Arial,sans-serif}}
main{{max-width:1100px;margin:auto;background:#fff;min-height:100vh;padding:30px clamp(14px,4vw,44px)}}
h1{{font-size:clamp(28px,5vw,42px);letter-spacing:-.04em;margin:0 0 6px}}p{{margin:6px 0}}.sub{{color:#4a6065;font-size:.9rem}}
.scroll{{overflow:auto}}table{{border-collapse:collapse;width:100%;font-size:14px;font-variant-numeric:tabular-nums;margin-top:14px}}
td,th{{border-bottom:1px solid #cbdcd9;padding:8px;text-align:left;white-space:nowrap}}th{{background:#edf3f1;vertical-align:bottom}}
tr.flag td:first-child::before{{content:"⚑ ";color:#ae5936}}tr.flag{{background:#fff6ee}}
</style></head><body><main><h1>ConformerLens screen</h1><p>{title}</p>
<p class="sub">Groups are ranked by how far the minimum-energy conformer lies from the Boltzmann-weighted mean
of the supplied conformers. A large value means a single-geometry result is unrepresentative under these energies;
consider a full ensemble or better relative energies for those groups. {flag_note}</p>
<p class="sub">The steepest slope is the largest |∂mean/∂E| over conformers: the conformer whose energy matters most.
With a tolerance, the last column is the smallest error bound on every conformer's energy (each may be off by up to
that much, in either direction) for which some combination of errors moves the mean by the tolerance; smaller means
more fragile. Weights are conditional on each supplied conformer list.</p>
<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>
{body}
</tbody></table></div><p class="sub">{source}</p></main></body></html>
"""
