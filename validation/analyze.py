"""Pre-registered analysis (PREREGISTRATION.md, sections 6-7). Run once, on the finished arm B.

    py -3.13 -I validation/analyze.py collected_arm_B.json results_arm_B      confirmatory (arm B)
    py -3.13 -I validation/analyze.py collected_arm_A.json results_arm_A --descriptive   arm A, E4 only

Standard library and the conformerlens package only. Writes results.json and summary.md into the output folder.
"""
import argparse
import json
import math
from pathlib import Path
import random
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from conformerlens.core import Conformer, critical_energy_error, evaluate  # noqa: E402
from conformerlens.inputs import TO_KCAL  # noqa: E402

PROTOCOL = json.loads((HERE / "protocol.json").read_text(encoding="utf-8"))
T = PROTOCOL["temperature_K"]
TOL = PROTOCOL["tolerance_D"]
LABEL = PROTOCOL["label_threshold_D"]
HARTREE = TO_KCAL["hartree"]


def ensemble(energies_hartree, values):
    low = min(energies_hartree)
    return [Conformer(f"c{i}", (e - low) * HARTREE, v) for i, (e, v) in enumerate(zip(energies_hartree, values,
                                                                                        strict=True))]


def molecule_metrics(m):
    """Labels and scores of one complete molecule, following PREREGISTRATION.md section 6."""
    confs = m["conformers"]
    ref = [c for c in confs if c["in_reference"]]
    out = {"molecule_id": m["molecule_id"], "n_kept": len(confs), "n_reference": len(ref)}
    ref_rows = ensemble([c["reference_hartree"] for c in ref], [c["reference_dipole"] for c in ref])
    ref_eval = evaluate(ref_rows, T)
    out["reference_mean_D"] = ref_eval["mean"]
    out["single_conformer_error_D"] = ref_eval["single_conformer_deviation"] if len(ref) > 1 else 0.0
    out["at_risk"] = out["single_conformer_error_D"] > LABEL
    gfn2_on_ref = evaluate(ensemble([c["gfn2_hartree"] for c in ref], [c["reference_dipole"] for c in ref]), T)
    out["gfn2_weight_error_D"] = abs(gfn2_on_ref["mean"] - ref_eval["mean"])
    out["gfn2_ensemble_at_risk"] = out["gfn2_weight_error_D"] > LABEL
    for tag, key in (("b973c", "b973c_dipole"), ("xtb", "xtb_dipole")):
        usable = [c for c in confs if c[key] is not None]
        if len(usable) != len(confs):
            out[f"critical_{tag}_kcal"] = out[f"single_minus_mean_{tag}_D"] = None
            continue
        cheap = ensemble([c["gfn2_hartree"] for c in confs], [c[key] for c in confs])
        if len(cheap) > 1:
            crit = critical_energy_error(cheap, T, TOL)["critical_energy_error_kcal"]
            dev = evaluate(cheap, T)["single_conformer_deviation"]
        else:
            crit, dev = None, 0.0
        out[f"critical_{tag}_kcal"] = math.inf if crit is None else crit
        out[f"single_minus_mean_{tag}_D"] = dev
    # E5, exploratory: labels under alternative references where those were computed
    dl = [c for c in ref if c["dlpno_hartree"] is not None]
    if len(dl) >= 1:
        e = evaluate(ensemble([c["dlpno_hartree"] for c in dl], [c["reference_dipole"] for c in dl]), T)
        out["at_risk_dlpno"] = (e["single_conformer_deviation"] if len(dl) > 1 else 0.0) > LABEL
    if ref and all(c["mrrho_hartree"] is not None for c in ref):
        e = evaluate(ensemble([c["reference_hartree"] + c["mrrho_hartree"] for c in ref],
                              [c["reference_dipole"] for c in ref]), T)
        out["at_risk_mrrho"] = (e["single_conformer_deviation"] if len(ref) > 1 else 0.0) > LABEL
    return out


def auc(labels, scores):
    """Mann-Whitney AUC: P(score of a random positive > score of a random negative), ties count one half."""
    pairs = sorted(zip(scores, labels, strict=True), key=lambda p: p[0])
    ranks, i = [0.0] * len(pairs), 0
    while i < len(pairs):
        j = i
        while j + 1 < len(pairs) and pairs[j + 1][0] == pairs[i][0]:
            j += 1
        for k in range(i, j + 1):
            ranks[k] = (i + j) / 2 + 1
        i = j + 1
    pos = sum(1 for _, y in pairs if y)
    neg = len(pairs) - pos
    if not pos or not neg:
        return None
    return (sum(r for r, (_, y) in zip(ranks, pairs, strict=True) if y) - pos * (pos + 1) / 2) / (pos * neg)


def bootstrap(labels, score_a, score_b=None):
    """Percentile intervals of AUC(a) and, if given, of the paired difference AUC(a) - AUC(b)."""
    rng = random.Random(PROTOCOL["bootstrap"]["seed"])
    n, a_draws, d_draws = len(labels), [], []
    for _ in range(PROTOCOL["bootstrap"]["draws"]):
        idx = [rng.randrange(n) for _ in range(n)]
        y = [labels[i] for i in idx]
        if all(y) or not any(y):
            continue
        a = auc(y, [score_a[i] for i in idx])
        a_draws.append(a)
        if score_b is not None:
            d_draws.append(a - auc(y, [score_b[i] for i in idx]))
    return percentile_interval(a_draws), (percentile_interval(d_draws) if score_b is not None else None)


def percentile_interval(draws):
    draws = sorted(draws)

    def q(p):
        pos = p * (len(draws) - 1)
        lo = int(pos)
        return draws[lo] + (pos - lo) * (draws[min(lo + 1, len(draws) - 1)] - draws[lo])
    return [q(0.025), q(0.975)] if draws else [None, None]


def clopper_pearson_upper(k, n, alpha=0.05):
    """One-sided upper confidence bound for a binomial proportion (exact)."""
    if n == 0:
        return None
    if k >= n:
        return 1.0

    def cdf(p):
        return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k + 1))
    lo, hi = k / n, 1.0
    for _ in range(100):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if cdf(mid) > alpha else (lo, mid)
    return hi


def recall_at(labels, scores, fraction):
    """Share of positives among the `fraction` highest scores; ties at the cut-off count proportionally."""
    k = round(fraction * len(labels))
    pos = sum(labels)
    if not pos:
        return None
    if k == 0:
        return 0.0
    cut = sorted(scores, reverse=True)[k - 1]
    above = [y for y, s in zip(labels, scores, strict=True) if s > cut]
    tied = [y for y, s in zip(labels, scores, strict=True) if s == cut]
    return (sum(above) + sum(tied) * (k - len(above)) / len(tied)) / pos


def fragility(crit):
    """Higher = more fragile; out of reach (inf) ranks last."""
    return [-c if c != math.inf else -1e12 for c in crit]


def confirmatory(rows):
    succ = PROTOCOL["analysis"]["success"]
    y = [r["at_risk"] for r in rows]
    score = fragility([r["critical_b973c_kcal"] for r in rows])
    comp = [r["single_minus_mean_b973c_D"] for r in rows]
    positives = sum(y)
    enough = positives >= PROTOCOL["analysis"]["minimum_positives_for_H1"]
    res = {"n_complete": len(rows), "positives": positives}
    a = auc(y, score)
    (lo, hi), (dlo, dhi) = bootstrap(y, score, comp)
    res["H1"] = {"auc": a, "ci": [lo, hi], "rule": succ["H1"],
                 "verdict": "inconclusive (underpowered)" if not enough else
                 ("supported" if lo is not None and lo > 0.70 else "not supported")}
    out = [r for r in rows if r["critical_b973c_kcal"] == math.inf]
    k = sum(r["at_risk"] for r in out)
    upper = clopper_pearson_upper(k, len(out))
    # Below this many, even zero at-risk molecules cannot bring the upper bound under 0.10 (n >= 29 needed).
    min_out = PROTOCOL["analysis"]["minimum_out_of_reach_for_H2"]
    res["H2"] = {"out_of_reach": len(out), "at_risk_among_them": k, "upper_95": upper, "rule": succ["H2"],
                 "verdict": f"inconclusive (fewer than {min_out} molecules out of reach)" if len(out) < min_out
                 else ("supported" if upper <= 0.10 else "not supported")}
    res["H3"] = {"auc_primary": a, "auc_comparison": auc(y, comp), "difference": None if a is None else a - auc(y, comp),
                 "difference_ci": [dlo, dhi], "rule": succ["H3"],
                 "verdict": "inconclusive (underpowered)" if not enough else
                 ("supported" if dlo is not None and dlo > 0 else "not supported")}
    res["E1_recall_at_30pct"] = recall_at(y, score, PROTOCOL["flag_fraction"])
    xr = [r for r in rows if r["critical_xtb_kcal"] is not None]
    res["E2_auc_xtb_dipoles"] = auc([r["at_risk"] for r in xr], fragility([r["critical_xtb_kcal"] for r in xr]))
    res["E3_auc_secondary_label"] = auc([r["gfn2_ensemble_at_risk"] for r in rows], score)
    for key in ("at_risk_dlpno", "at_risk_mrrho"):
        sub = [r for r in rows if key in r]
        res[f"E5_label_agreement_{key[8:]}"] = (None if not sub else
                                                 {"n": len(sub), "agree": sum(r[key] == r["at_risk"] for r in sub)})
    return res


def descriptive(rows, molecules):
    bench = {m["molecule_id"]: m.get("benchmark_err_single_D") for m in molecules}
    pairs = [(r["single_conformer_error_D"], bench[r["molecule_id"]]) for r in rows
             if bench.get(r["molecule_id"]) is not None]
    return {"n_complete": len(rows),
            "at_risk_crest_ensemble": sum(r["at_risk"] for r in rows),
            "at_risk_benchmark_10_conformers": sum(b > LABEL for _, b in pairs),
            "crest_larger_than_benchmark": sum(c > b for c, b in pairs),
            "pairs": [{"molecule_id": r["molecule_id"], "crest_D": r["single_conformer_error_D"],
                       "benchmark_D": bench[r["molecule_id"]]} for r in rows]}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("collected")
    p.add_argument("out")
    p.add_argument("--descriptive", action="store_true", help="Arm A (E4): no hypothesis tests.")
    args = p.parse_args()
    data = json.loads(Path(args.collected).read_text(encoding="utf-8"))
    molecules = data["molecules"]
    complete = [m for m in molecules if m["status"] == "ok"]
    rows = [molecule_metrics(m) for m in complete]
    result = {"protocol_version": PROTOCOL["protocol_version"], "selection": data["selection"],
              "n_selected": len(molecules),
              "failures": {m["molecule_id"]: m["status"] for m in molecules if m["status"] != "ok"},
              "analysis": descriptive(rows, molecules) if args.descriptive else confirmatory(rows),
              "per_molecule": rows}
    out = Path(args.out)
    out.mkdir(exist_ok=True)
    (out / "results.json").write_text(json.dumps(plain(result), indent=1, allow_nan=False) + "\n", encoding="utf-8")
    (out / "summary.md").write_text(summary(result, args.descriptive), encoding="utf-8")
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    print((out / "summary.md").read_text(encoding="utf-8"))


def plain(o):
    """Strict JSON: an infinite critical energy error is written as "out of reach"."""
    if isinstance(o, dict):
        return {k: plain(v) for k, v in o.items()}
    if isinstance(o, list):
        return [plain(v) for v in o]
    if isinstance(o, float) and math.isinf(o):
        return "out of reach"
    return o


def fmt(x, nd=3):
    return "n/a" if x is None else (f"{x:.{nd}f}" if isinstance(x, float) else str(x))


def summary(res, descriptive_mode):
    a = res["analysis"]
    lines = [f"# Validation results ({res['selection']})", "",
             f"Selected {res['n_selected']}, complete {a['n_complete']}, failed {len(res['failures'])}.", ""]
    if res["n_selected"] and len(res["failures"]) / res["n_selected"] > 0.20:
        lines += ["**More than 20% of the selected molecules failed.**", ""]
    if descriptive_mode:
        lines += [f"At risk with CREST ensembles: {a['at_risk_crest_ensemble']}; with the benchmark's "
                  f"10 conformers: {a['at_risk_benchmark_10_conformers']}; CREST-ensemble error larger in "
                  f"{a['crest_larger_than_benchmark']} of {len(a['pairs'])} molecules (descriptive, E4)."]
        return "\n".join(lines) + "\n"
    h1, h2, h3 = a["H1"], a["H2"], a["H3"]
    lines += [f"At-risk molecules: {a['positives']}", "",
              "| Hypothesis | Result | Rule | Verdict |", "|---|---|---|---|",
              f"| H1 discrimination | AUC {fmt(h1['auc'])} [{fmt(h1['ci'][0])}–{fmt(h1['ci'][1])}] | {h1['rule']} | "
              f"{h1['verdict']} |",
              f"| H2 negative filter | {h2['at_risk_among_them']} of {h2['out_of_reach']} out of reach at risk, upper "
              f"bound {fmt(h2['upper_95'])} | {h2['rule']} | {h2['verdict']} |",
              f"| H3 improvement | ΔAUC {fmt(h3['difference'])} [{fmt(h3['difference_ci'][0])}–"
              f"{fmt(h3['difference_ci'][1])}] | {h3['rule']} | {h3['verdict']} |", "",
              "Exploratory: " + "; ".join(f"{k} = {fmt(v) if not isinstance(v, dict) else v}"
                                          for k, v in a.items() if k.startswith("E"))]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    main()
