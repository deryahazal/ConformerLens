"""Error budget of conformer-averaged dipole moments on the Folmsbee-Hutchison benchmark.

Usage:  py -3.13 -I benchmark/analysis.py <results_dir>

Reads conformers_neutral_with_proxy.csv (from validate_mapping.py) and writes
summary tables to <results_dir>. Reference: DLPNO-CCSD(T)/cc-pVTZ electronic
energies with B3LYP-D3BJ/def2-TZVP dipoles, 298.15 K, neutral molecules only.
All bootstrap intervals resample molecules (1,000 draws, seed 2026).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

sys.stdout.reconfigure(encoding="utf-8")
RES = Path(sys.argv[1])
RT = 0.00198720425864083 * 298.15
THRESH = (0.25, 0.5, 1.0)
rng = np.random.default_rng(2026)

df = pd.read_csv(RES / "conformers_neutral_with_proxy.csv")
ENERGY_LABEL = {
    "E_dlpno": "DLPNO-CCSD(T)/cc-pVTZ", "E_mp2": "RI-MP2/cc-pVTZ", "E_wb97": "ωB97X-D3/def2-TZVP",
    "E_b3lypTZ": "B3LYP-D3BJ/def2-TZVP", "E_b3lypSVP": "B3LYP-D3BJ/def2-SVP",
    "E_pbe": "PBE-D3BJ/def2-TZVP", "E_pbeSVP": "PBE-D3BJ/def2-SVP", "E_b973c": "B97-3c",
    "E_pbeh3c": "PBEh-3c", "E_gfn0": "GFN0-xTB", "E_gfn1": "GFN1-xTB", "E_gfn2": "GFN2-xTB",
    "E_pm7HOF": "PM7", "E_mmff": "MMFF94", "E_uff": "UFF", "E_gaff": "GAFF",
    "E_ani1x": "ANI-1x", "E_ani1cc": "ANI-1ccx", "E_ani2": "ANI-2x",
}
DIPOLES = ["mu_b3lyp", "mu_pbe", "mu_wb97x", "mu_b973c", "mu_pbeh3c", "mu_mp2", "mu_dlpno"]


def quality_filter(frame):
    """Drop a secondary dipole method for a molecule when its mapping looks shifted."""
    frame = frame.copy()
    dropped = {}
    for m in DIPOLES[1:]:
        n = 0
        for mol, g in frame.dropna(subset=["mu_b3lyp", m]).groupby("molecule"):
            a, b = g.mu_b3lyp.to_numpy(), g[m].to_numpy()
            err = [np.abs(np.roll(b, k) - a).max() for k in range(len(a))]
            if len(a) > 1 and min(err[1:]) < err[0] - 0.1:
                frame.loc[frame.molecule == mol, m] = np.nan
                n += 1
        dropped[m] = n
    return frame, dropped


df, dropped = quality_filter(df)


def weights(stab, rt=RT):
    """stab: larger = more stable (kcal/mol). Returns Boltzmann weights."""
    e = (stab.max() - stab) / rt
    w = np.exp(-e)
    return w / w.sum()


def ens(stab, mu, rt=RT):
    w = weights(stab, rt)
    return float(w @ mu), float(np.sqrt(w @ mu**2)), w


def per_molecule(frame, ref_e="E_dlpno", ref_mu="mu_b3lyp"):
    rows = []
    for mol, g in frame.groupby("molecule"):
        g = g.dropna(subset=[ref_e, ref_mu])
        if len(g) < 2:
            continue
        s, mu = g[ref_e].to_numpy(), g[ref_mu].to_numpy()
        mean, rms, w = ens(s, mu)
        imin = int(np.argmax(s))
        r = {"molecule": mol, "n_conf": len(g), "natoms": int(g.natoms.iloc[0]),
             "dE_max": float(np.ptp(s)), "n_within_2kcal": int(((s.max() - s) <= 2.0).sum()),
             "mu_range": float(np.ptp(mu)), "mean_ref": mean, "rms_ref": rms,
             "mu_min_ref": float(mu[imin]), "w_max": float(w.max()),
             "n_within_1kcal": int(((s.max() - s) <= 1.0).sum()),
             "err_single": abs(mu[imin] - mean), "err_single_rms": abs(mu[imin] - rms),
             "err_random": float(np.mean(np.abs(mu - mean))),
             "err_uniform": abs(mu.mean() - mean), "gap_rms_vs_mean": rms - mean}
        for e in ENERGY_LABEL:
            if e == ref_e:
                continue
            col = g[e].to_numpy()
            if np.isnan(col).any():
                r[f"ens_{e}"] = r[f"sgl_{e}"] = np.nan
                continue
            r[f"ens_{e}"] = abs(ens(col, mu)[0] - mean)
            r[f"sgl_{e}"] = abs(mu[int(np.argmax(col))] - mean)
        # cheap screen inputs (no reference information)
        for tag, e, m in (("gfn2_gast", "E_gfn2", "mu_gasteiger"), ("gfn2_b973c", "E_gfn2", "mu_b973c"),
                          ("mmff_gast", "E_mmff", "mu_gasteiger")):
            ce, cm = g[e].to_numpy(), g[m].to_numpy()
            if np.isnan(ce).any() or np.isnan(cm).any():
                r[f"scr_{tag}"] = r[f"cheapens_{tag}"] = np.nan
                continue
            cmean = ens(ce, cm)[0]
            r[f"scr_{tag}"] = abs(cm[int(np.argmax(ce))] - cmean)   # predicted single-conformer error
            r[f"cheapens_{tag}"] = abs(cmean - mean) if m != "mu_gasteiger" else np.nan
        cm = g.mu_gasteiger.to_numpy()
        r["scr_gast_range"] = float(np.ptp(cm)) if not np.isnan(cm).any() else np.nan
        ce = g.E_gfn2.to_numpy()
        r["scr_gfn2_nlow"] = int(((ce.max() - ce) <= 1.0).sum()) if not np.isnan(ce).any() else np.nan
        rows.append(r)
    return pd.DataFrame(rows)


def recall_at(labels, scores, fraction):
    """Share of positives among the `fraction` highest scores, with ties at the cut counted proportionally.

    This is the expected recall under random tie-breaking, so it does not depend on how a sort orders equal
    scores (which changed between numpy versions for integer-valued scores).
    """
    y, s = np.asarray(labels, dtype=bool), np.asarray(scores, dtype=float)
    k = int(round(fraction * len(y)))
    if k == 0 or not y.any():
        return 0.0
    cut = np.sort(s)[::-1][k - 1]
    above, tied = s > cut, s == cut
    caught = y[above].sum() + y[tied].sum() * (k - above.sum()) / tied.sum()
    return float(caught / y.sum())


def boot(values, stat, gen=None):
    gen = gen or rng
    v = np.asarray(values, dtype=float)
    v = v[~np.isnan(v)]
    draws = [stat(v[gen.integers(0, len(v), len(v))]) for _ in range(1000)]
    return stat(v), np.percentile(draws, 2.5), np.percentile(draws, 97.5), len(v)


def describe(values, gen=None):
    out = {}
    est, lo, hi, n = boot(values, np.median, gen)
    out["n"], out["median"], out["median_ci"] = n, est, [lo, hi]
    v = np.asarray(values, dtype=float)
    v = v[~np.isnan(v)]
    out["p90"], out["max"] = float(np.percentile(v, 90)), float(v.max())
    for t in THRESH:
        est, lo, hi, _ = boot(values, lambda x, t=t: np.mean(x > t), gen)
        out[f"frac_gt_{t}"], out[f"frac_gt_{t}_ci"] = est, [lo, hi]
    return out


pm = per_molecule(df)
pm.to_csv(RES / "per_molecule.csv", index=False)
summary = {"n_molecules": len(pm), "n_conformers": int(pm.n_conf.sum()),
           "quality_filter_dropped_molecules": dropped,
           "dataset": {"n_conf_median": float(pm.n_conf.median()),
                       "mu_range": describe(pm.mu_range),
                       "w_max_median": float(pm.w_max.median()),
                       "dE_max_median_kcal": float(pm.dE_max.median()),
                       "n_within_2kcal_median": float(pm.n_within_2kcal.median()),
                       "frac_with_all_conformers_within_2kcal": float((pm.n_within_2kcal == pm.n_conf).mean()),
                       "frac_w_max_below_0.5": float((pm.w_max < .5).mean())}}

# A. Representation error at the reference level of theory
summary["single_conformer"] = {
    "lowest_energy_conformer": describe(pm.err_single),
    "lowest_energy_conformer_vs_rms_dipole": describe(pm.err_single_rms),
    "random_conformer_expected": describe(pm.err_random),
    "unweighted_mean_of_conformers": describe(pm.err_uniform),
    "rms_minus_mean_dipole": describe(pm.gap_rms_vs_mean),
}

# B. Energy-method error (B3LYP dipoles fixed)
rows = []
for e, label in ENERGY_LABEL.items():
    if e == "E_dlpno":
        continue
    d_ens, d_sgl = describe(pm[f"ens_{e}"]), describe(pm[f"sgl_{e}"])
    rows.append({"energy_method": label, "n": d_ens["n"],
                 "ensemble_median_D": d_ens["median"], "ensemble_p90_D": d_ens["p90"],
                 "ensemble_frac_gt_0.5": d_ens["frac_gt_0.5"],
                 "ensemble_frac_gt_0.5_ci": d_ens["frac_gt_0.5_ci"],
                 "single_median_D": d_sgl["median"], "single_frac_gt_0.5": d_sgl["frac_gt_0.5"],
                 "single_frac_gt_0.5_ci": d_sgl["frac_gt_0.5_ci"]})
energy_table = pd.DataFrame(rows).sort_values("ensemble_frac_gt_0.5")
energy_table.to_csv(RES / "energy_method_table.csv", index=False)
summary["energy_methods"] = energy_table.to_dict(orient="records")

# C. Error budget on the subset with DLPNO dipoles: reference = DLPNO energies + DLPNO dipoles
budget = {}
sub = df.dropna(subset=["mu_dlpno"])
pm_d = per_molecule(sub, "E_dlpno", "mu_dlpno").set_index("molecule")
budget["n_molecules"] = len(pm_d)
budget["single_conformer"] = describe(pm_d.err_single)
for e in ("E_b3lypTZ", "E_b973c", "E_gfn2", "E_mmff"):
    budget[f"energy_only_{ENERGY_LABEL[e]}"] = describe(pm_d[f"ens_{e}"])
for m in DIPOLES[:-1]:
    errs = []
    for mol, g in sub.groupby("molecule"):
        g = g.dropna(subset=["E_dlpno", "mu_dlpno", m])
        if len(g) < 2 or mol not in pm_d.index or len(g) != pm_d.loc[mol, "n_conf"]:
            continue
        errs.append(abs(ens(g.E_dlpno.to_numpy(), g[m].to_numpy())[0] - pm_d.loc[mol, "mean_ref"]))
        pm_d.loc[mol, f"dip_{m}"] = errs[-1]
    budget[f"dipole_only_{m[3:]}"] = describe(errs)
# fully cheap ensemble vs expensive single conformer, both against DLPNO/DLPNO
errs = []
for mol, g in sub.groupby("molecule"):
    g = g.dropna(subset=["E_gfn2", "mu_b973c", "E_dlpno", "mu_dlpno"])
    if len(g) < 2 or mol not in pm_d.index or len(g) != pm_d.loc[mol, "n_conf"]:
        continue
    errs.append(abs(ens(g.E_gfn2.to_numpy(), g.mu_b973c.to_numpy())[0] - pm_d.loc[mol, "mean_ref"]))
    pm_d.loc[mol, "cheap_gfn2_b973c"] = errs[-1]
budget["cheap_ensemble_GFN2_E_B97-3c_mu"] = describe(errs)
pm_d.to_csv(RES / "per_molecule_dlpno_reference.csv")
summary["error_budget_dlpno_reference"] = budget

# D. Cheap ensemble vs expensive single conformer, main reference
summary["cheap_vs_expensive"] = {
    "cheap_ensemble_GFN2_E_B97-3c_mu": describe(pm.cheapens_gfn2_b973c),
    "expensive_single_conformer_DLPNO_min_B3LYP_mu": describe(pm.err_single),
}

# E. Screening: who needs an ensemble? Label = reference single-conformer error > 0.5 D
screen = {}
y = (pm.err_single > 0.5).astype(int)
screen["positives"] = int(y.sum())
screen["prevalence"] = float(y.mean())
for col, label in (("scr_gfn2_gast", "GFN2 energies + Gasteiger dipoles (ConformerLens score)"),
                   ("scr_mmff_gast", "MMFF energies + Gasteiger dipoles (ConformerLens score)"),
                   ("scr_gfn2_b973c", "GFN2 energies + B97-3c dipoles (ConformerLens score)"),
                   ("scr_gast_range", "Gasteiger dipole range only"),
                   ("scr_gfn2_nlow", "GFN2 conformers within 1 kcal/mol only")):
    ok = pm[col].notna()
    s, t = pm.loc[ok, col].to_numpy(), y[ok].to_numpy()
    auc = roc_auc_score(t, s)
    aucs = []
    for _ in range(1000):
        i = rng.integers(0, len(s), len(s))
        if t[i].min() != t[i].max():
            aucs.append(roc_auc_score(t[i], s[i]))
    rec = {f"recall_flag_top_{int(frac*100)}pct": recall_at(t, s, frac) for frac in (0.1, 0.2, 0.3)}
    screen[label] = {"n": int(ok.sum()), "auc": float(auc),
                     "auc_ci": [float(np.percentile(aucs, 2.5)), float(np.percentile(aucs, 97.5))], **rec}
summary["screening"] = screen

# F. The demo molecule with its full ensemble
g = df[df.molecule == "omegacsd_CNBPCT"]
summary["CNBPCT_full_ensemble"] = {
    lab: ens(g[e].to_numpy(), g.mu_b3lyp.to_numpy())[0]
    for e, lab in (("E_dlpno", "DLPNO-CCSD(T)"), ("E_b3lypTZ", "B3LYP-D3BJ"), ("E_gfn2", "GFN2-xTB"))}
summary["CNBPCT_full_ensemble"]["lowest_energy_conformer_DLPNO"] = g.conformer.iloc[int(np.argmax(g.E_dlpno))]

# Sections G and H were added later. They draw from their own generator so that every number
# above stays identical to the first published run.
rng2 = np.random.default_rng(2027)
STRATEGIES = {"single_conformer_DLPNO_min": None, "ensemble_B3LYP_weights": "E_b3lypTZ",
              "ensemble_GFN2_weights": "E_gfn2", "ensemble_MMFF94_weights": "E_mmff", "unweighted_mean": "uniform"}


def strategy_errors(frame, rt):
    """Absolute and relative ⟨|μ|⟩ error of each strategy against DLPNO energies + B3LYP dipoles at one temperature."""
    rows = []
    for mol, g in frame.groupby("molecule"):
        g = g.dropna(subset=["E_dlpno", "mu_b3lyp", "E_b3lypTZ", "E_gfn2", "E_mmff"])
        if len(g) < 2:
            continue
        mu, ref = g.mu_b3lyp.to_numpy(), ens(g.E_dlpno.to_numpy(), g.mu_b3lyp.to_numpy(), rt)[0]
        r = {"molecule": mol, "mean_ref": ref}
        for name, e in STRATEGIES.items():
            if e is None:
                est = mu[int(np.argmax(g.E_dlpno.to_numpy()))]
            elif e == "uniform":
                est = mu.mean()
            else:
                est = ens(g[e].to_numpy(), mu, rt)[0]
            r[name] = abs(est - ref)
        rows.append(r)
    return pd.DataFrame(rows)


# G. Robustness: error threshold, temperature, relative error
robust = {}
base_err = strategy_errors(df, RT)
robust["thresholds"] = {
    name: {k: v for k, v in describe(base_err[name], rng2).items() if k.startswith("frac_gt") or k == "n"}
    for name in STRATEGIES}
robust["temperature_frac_gt_0.5"] = {}
for temp in (200.0, 250.0, 298.15, 350.0, 400.0):
    errs = strategy_errors(df, 0.00198720425864083 * temp)
    robust["temperature_frac_gt_0.5"][str(temp)] = {name: float((errs[name] > 0.5).mean()) for name in STRATEGIES}
sel = base_err[base_err.mean_ref >= 1.0]  # relative error is unstable for nearly apolar molecules
robust["relative_error"] = {"n_molecules_mean_ref_ge_1D": len(sel)}
for name in STRATEGIES:
    rel = sel[name] / sel.mean_ref
    robust["relative_error"][name] = {
        f"frac_gt_{p}pct": boot(rel, lambda x, p=p: np.mean(x > p / 100), rng2)[:3] for p in (10, 25)}
summary["robustness"] = robust

# H. Screening from the 2D structure only (descriptors_2d.py), same at-risk label as section E
desc_path = RES / "descriptors_2d.csv"
if desc_path.exists():
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold, cross_val_predict
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler

    desc = pd.read_csv(desc_path)
    data = pm[["molecule", "err_single"]].merge(desc, on="molecule")
    y2 = (data.err_single > 0.5).astype(int).to_numpy()
    features = [c for c in desc.columns if c != "molecule"]
    screen2d = {"n": len(data), "positives": int(y2.sum()), "single_descriptor_auc": {}}
    for c in features:
        screen2d["single_descriptor_auc"][c] = float(roc_auc_score(y2, data[c]))
    model = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000))
    cv_aucs = []
    for rep in range(20):
        folds = StratifiedKFold(n_splits=5, shuffle=True, random_state=2027 + rep)
        oof = cross_val_predict(model, data[features], y2, cv=folds, method="predict_proba")[:, 1]
        cv_aucs.append(roc_auc_score(y2, oof))
    screen2d["logistic_all_descriptors_cv_auc"] = {
        "mean": float(np.mean(cv_aucs)), "range": [float(min(cv_aucs)), float(max(cv_aucs))],
        "protocol": "5-fold stratified CV, out-of-fold AUC, repeated with 20 seeds"}
    summary["screening_2d"] = screen2d

# I. Screening by the critical energy error of the ConformerLens package (added after section H; own generator).
# The score is computed with the package itself, so the benchmark measures exactly what the tool reports.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from conformerlens.core import Conformer, critical_energy_error  # noqa: E402

rng3 = np.random.default_rng(2028)
CRIT_INPUTS = {"gfn2_b973c": ("E_gfn2", "mu_b973c"), "gfn2_gasteiger": ("E_gfn2", "mu_gasteiger")}
crit_rows = []
for mol, g in df.groupby("molecule"):
    if mol not in set(pm.molecule):
        continue
    r = {"molecule": mol}
    ref = g.dropna(subset=["E_dlpno", "mu_b3lyp"])  # the same conformers as the reference label (section A)
    for tag, (e, m) in CRIT_INPUTS.items():
        h = ref.dropna(subset=[e, m])
        for tol in (0.25, 0.5, 1.0):
            r[f"crit_{tag}_{tol}"] = np.nan
            if len(h) == len(ref) and len(h) >= 2:
                stab = h[e].to_numpy()
                confs = [Conformer(c, float(stab.max() - s), float(v))
                         for c, s, v in zip(h.conformer, stab, h[m], strict=True)]
                crit = critical_energy_error(confs, 298.15, tol)["critical_energy_error_kcal"]
                r[f"crit_{tag}_{tol}"] = np.inf if crit is None else crit
    crit_rows.append(r)
crit_df = pm[["molecule", "err_single", "ens_E_gfn2", "scr_gfn2_b973c"]].merge(pd.DataFrame(crit_rows), on="molecule")
crit_df.to_csv(RES / "screening_critical.csv", index=False)


def auc_with_ci(y, score, gen, other=None):
    """AUC, bootstrap 95% CI and, if `other` is given, the paired bootstrap CI of AUC(score) - AUC(other)."""
    y, score = np.asarray(y), np.asarray(score, dtype=float)
    score = np.where(np.isinf(score), np.sign(score) * 1e9, score)  # out of reach ranks last, ties kept
    out = {"auc": float(roc_auc_score(y, score))}
    draws, diffs = [], []
    if other is not None:
        other = np.asarray(other, dtype=float)
        out["auc_reference"] = float(roc_auc_score(y, other))
    for _ in range(1000):
        i = gen.integers(0, len(y), len(y))
        if y[i].min() == y[i].max():
            continue
        a = roc_auc_score(y[i], score[i])
        draws.append(a)
        if other is not None:
            diffs.append(a - roc_auc_score(y[i], other[i]))
    out["auc_ci"] = [float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))]
    if other is not None:
        out["auc_minus_reference"] = out["auc"] - out["auc_reference"]
        out["auc_minus_reference_ci"] = [float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))]
    for frac in (0.1, 0.2, 0.3):
        out[f"recall_flag_top_{int(frac * 100)}pct"] = recall_at(y, score, frac)
    return out


crit_summary = {"tolerance_D": 0.5, "n": len(crit_df),
                "out_of_reach_gfn2_b973c": int(np.isinf(crit_df["crit_gfn2_b973c_0.5"]).sum()),
                "reference_score": "single-conformer deviation, GFN2 energies + B97-3c dipoles (section E)"}
labels = {"single_conformer_error_gt_0.5": crit_df.err_single > 0.5,
          "gfn2_ensemble_error_gt_0.5": crit_df.ens_E_gfn2 > 0.5}
ok = crit_df["crit_gfn2_b973c_0.5"].notna() & crit_df.scr_gfn2_b973c.notna()
for name, lab in labels.items():
    y = lab[ok].astype(int).to_numpy()
    unreachable = np.isinf(crit_df.loc[ok, "crit_gfn2_b973c_0.5"]).to_numpy()
    res = {"positives": int(y.sum()), "n": int(ok.sum()),
           "out_of_reach": int(unreachable.sum()), "positives_out_of_reach": int(y[unreachable].sum())}
    res["critical_error_gfn2_b973c"] = auc_with_ci(y, -crit_df.loc[ok, "crit_gfn2_b973c_0.5"], rng3,
                                                    other=crit_df.loc[ok, "scr_gfn2_b973c"])
    res["critical_error_gfn2_gasteiger"] = auc_with_ci(y, -crit_df.loc[ok, "crit_gfn2_gasteiger_0.5"], rng3)
    res["tolerance_sensitivity_auc"] = {
        str(t): float(roc_auc_score(y, np.where(np.isinf(-crit_df.loc[ok, f"crit_gfn2_b973c_{t}"]), -1e9,
                                                 -crit_df.loc[ok, f"crit_gfn2_b973c_{t}"])))
        for t in (0.25, 0.5, 1.0)}
    crit_summary[name] = res
summary["screening_critical_error"] = crit_summary

# J. Energy-gap errors against DLPNO-CCSD(T) and force-field outliers (added after section I; no random numbers).
# Gap error: the energy of each conformer above the DLPNO minimum conformer, method minus DLPNO, in kcal/mol.
analysed = df[df.molecule.isin(pm.molecule)].dropna(subset=["E_dlpno", "mu_b3lyp"])
gaps = {}
for e in ("E_b3lypTZ", "E_wb97", "E_b973c", "E_gfn2", "E_mmff"):
    errs = []
    for _mol, g in analysed.dropna(subset=[e]).groupby("molecule"):
        if len(g) < 2:
            continue
        ref, alt = g.E_dlpno.to_numpy(), g[e].to_numpy()
        i = int(np.argmax(ref))
        errs += list(np.abs(np.delete((alt[i] - alt) - (ref[i] - ref), i)))
    errs = np.array(errs)
    gaps[ENERGY_LABEL[e]] = {"n_gaps": len(errs), "mae_kcal": float(errs.mean()), "median_kcal": float(np.median(errs)),
                             "frac_gt_1kcal": float(np.mean(errs > 1.0))}
span = analysed.groupby("molecule").E_mmff.agg(lambda s: s.max() - s.min())
kept = pm[pm.molecule.isin(set(span[span <= 50.0].index))]
summary["energy_gap_errors"] = {
    "gap_error_vs_dlpno": gaps,
    "mmff_outliers": {"rule": "MMFF94 energy span over the molecule's conformers > 50 kcal/mol",
                      "n_molecules": int((span > 50.0).sum()),
                      "without_outliers_n": len(kept),
                      "without_outliers_frac_gt_0.5": {
                          "ensemble_MMFF94_weights": float((kept.ens_E_mmff > 0.5).mean()),
                          "unweighted_mean": float((kept.err_uniform > 0.5).mean()),
                          "single_conformer_DLPNO_min": float((kept.err_single > 0.5).mean())}}}


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return round(float(o), 4)
    if isinstance(o, np.integer):
        return int(o)
    return o


(RES / "summary.json").write_text(json.dumps(clean(summary), ensure_ascii=False, indent=1), encoding="utf-8")
print(json.dumps(clean(summary), ensure_ascii=False, indent=1))
