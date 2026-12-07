"""Figures for the conformer-averaged dipole benchmark.

Usage:  py -3.13 -I benchmark/figures.py <results_dir>
Writes fig1_method_ladder, fig2_error_budget, fig3_screening (.png at 300 dpi and .svg).
Static print figures: light surface only; every series is direct-labeled and the
numbers behind each figure are in the CSV/JSON files of <results_dir>.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RES = Path(sys.argv[1])
FIG = RES / "figures"
FIG.mkdir(exist_ok=True)

INK, INK2, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df", "#ffffff"
S1, S2, S3, S4 = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"   # validated categorical slots 1-4
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "figure.facecolor": SURF, "axes.facecolor": SURF, "svg.fonttype": "none",
})


def save(fig, name):
    for ext in ("png", "svg"):
        fig.savefig(FIG / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


summary = json.loads((RES / "summary.json").read_text(encoding="utf-8"))

# ---------- Figure 1: method ladder (dumbbell) ----------
CLASS = {"DFT / wavefunction": S1, "Semi-empirical / ML potential": S2, "Force field": S3}
cls = {m: "DFT / wavefunction" for m in ("ωB97X-D3/def2-TZVP", "RI-MP2/cc-pVTZ", "B3LYP-D3BJ/def2-TZVP", "PBE-D3BJ/def2-TZVP",
                                         "B97-3c", "PBE-D3BJ/def2-SVP", "B3LYP-D3BJ/def2-SVP", "PBEh-3c")}
cls.update({m: "Semi-empirical / ML potential" for m in ("ANI-1ccx", "GFN2-xTB", "ANI-1x", "GFN1-xTB", "ANI-2x",
                                                         "GFN0-xTB", "PM7")})
cls.update({m: "Force field" for m in ("GAFF", "MMFF94", "UFF")})
t = pd.DataFrame(summary["energy_methods"]).iloc[::-1].reset_index(drop=True)
ref_single = summary["single_conformer"]["lowest_energy_conformer"]["frac_gt_0.5"]
uniform = summary["single_conformer"]["unweighted_mean_of_conformers"]["frac_gt_0.5"]

fig, ax = plt.subplots(figsize=(6.6, 5.4))
for i, r in t.iterrows():
    c = CLASS[cls[r.energy_method]]
    lo, hi = r["ensemble_frac_gt_0.5_ci"]
    ax.plot([lo * 100, hi * 100], [i, i], color=MUTED, lw=1, solid_capstyle="round", zorder=1)
    ax.plot([r["ensemble_frac_gt_0.5"] * 100, r["single_frac_gt_0.5"] * 100], [i, i], color=c, lw=2, alpha=.35, zorder=2)
    ax.scatter(r["ensemble_frac_gt_0.5"] * 100, i, s=46, color=c, edgecolor=SURF, linewidth=1.5, zorder=3)
    ax.scatter(r["single_frac_gt_0.5"] * 100, i, s=46, facecolor=SURF, edgecolor=c, linewidth=1.8, zorder=3)
ax.set_yticks(range(len(t)), [f"{m}  (n={n})" if n < 600 else m for m, n in zip(t.energy_method, t.n, strict=True)])
for v, lab, ha, dx in ((ref_single, "single conformer at\nDLPNO-CCSD(T) minimum", "right", -0.4),
                       (uniform, "unweighted mean\n(no energies)", "left", 0.4)):
    ax.axvline(v * 100, color=INK2, lw=1, ls=(0, (4, 3)), zorder=0)
    ax.text(v * 100 + dx, len(t) + 0.9, lab, color=INK2, fontsize=7.5, va="top", ha=ha)
ax.set_xlabel("Molecules whose ⟨|μ|⟩ is off by more than 0.5 D (%)")
ax.set_xlim(0, 28)
ax.set_ylim(-0.7, len(t) + 1.0)
ax.grid(axis="y", visible=False)
handles = [plt.Line2D([], [], marker="o", ls="", color=c, markeredgecolor=SURF, markersize=7, label=k)
           for k, c in CLASS.items()]
handles += [plt.Line2D([], [], marker="o", ls="", color=INK2, markersize=7, label="Boltzmann average with this method's energies"),
            plt.Line2D([], [], marker="o", ls="", markerfacecolor=SURF, markeredgecolor=INK2, markersize=7,
                       label="Lowest-energy conformer under this method")]
ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.35, -0.1), ncol=2, frameon=False, fontsize=7.5)
ax.set_title("Averaging with approximate energies vs. picking one conformer\n"
             "Reference: DLPNO-CCSD(T) Boltzmann average, B3LYP dipoles, 298 K, 611 neutral molecules",
             loc="left", fontsize=9.5, color=INK)
save(fig, "fig1_method_ladder")

# ---------- Figure 2: error budget (exceedance curves) ----------
d = pd.read_csv(RES / "per_molecule_dlpno_reference.csv")
series = [("err_single", "Conformer choice\n(lowest-energy only)", S1),
          ("dip_mu_b3lyp", "Dipole method\n(B3LYP instead of DLPNO)", S2),
          ("ens_E_gfn2", "Energy method\n(GFN2-xTB weights)", S3),
          ("ens_E_b3lypTZ", "Energy method\n(B3LYP weights)", S4)]
x = np.linspace(0, 2, 401)
fig, ax = plt.subplots(figsize=(6.6, 4.2))
for col, lab, c in series:
    v = d[col].dropna().to_numpy()
    y = np.array([(v > xi).mean() for xi in x])
    y = np.where(y > 0, y, np.nan)
    ax.plot(x, y * 100, color=c, lw=2, solid_capstyle="round", label=lab.replace("\n", " "))
ax.legend(loc="upper right", frameon=False, fontsize=7.5, labelcolor=INK2)
ax.set_yscale("log")
ax.set_ylim(0.25, 100)
ax.set_yticks([0.3, 1, 3, 10, 30, 100], ["0.3", "1", "3", "10", "30", "100"])
ax.set_xlim(0, 2)
ax.set_xlabel("Absolute error in ⟨|μ|⟩ (D)")
ax.set_ylabel("Molecules with a larger error (%)")
ax.set_title(f"Error budget against DLPNO-CCSD(T) energies and DLPNO-job dipoles ({len(d)} molecules)\n"
             "Dipole-method error is a small, shared offset; conformer choice has the heavy tail",
             loc="left", fontsize=9.5, color=INK)
save(fig, "fig2_error_budget")

# ---------- Figure 3: screening ----------
pm = pd.read_csv(RES / "per_molecule.csv").merge(
    pd.read_csv(RES / "screening_critical.csv")[["molecule", "crit_gfn2_b973c_0.5"]], on="molecule", how="left")
pm["neg_crit"] = -pm["crit_gfn2_b973c_0.5"].replace(np.inf, 1e9)  # out of reach ranks last
y = (pm.err_single > 0.5).to_numpy()
crit_auc = summary["screening_critical_error"]["single_conformer_error_gt_0.5"]["critical_error_gfn2_b973c"]["auc"]
screens = [("neg_crit", "Critical energy error, GFN2 + B97-3c", S1, crit_auc),
           ("scr_gfn2_b973c", "Single − mean, GFN2 + B97-3c", S2,
            summary["screening"]["GFN2 energies + B97-3c dipoles (ConformerLens score)"]["auc"]),
           ("scr_gfn2_gast", "Single − mean, GFN2 + Gasteiger", S3,
            summary["screening"]["GFN2 energies + Gasteiger dipoles (ConformerLens score)"]["auc"]),
           ("scr_gast_range", "Gasteiger dipole range only", S4,
            summary["screening"]["Gasteiger dipole range only"]["auc"])]
fig, ax = plt.subplots(figsize=(5.8, 4.4))
frac = np.linspace(0, 1, 201)
for col, lab, c, auc in screens:
    ok = (pm[col].notna() & pm.scr_gfn2_b973c.notna()).to_numpy()
    s, t_ = pm[col].to_numpy()[ok], y[ok]
    order = t_[np.argsort(-s, kind="stable")]
    rec = [order[: int(round(f * len(s)))].sum() / t_.sum() for f in frac]
    ax.plot(frac * 100, np.array(rec) * 100, color=c, lw=2, label=f"{lab} (AUC {auc:.2f})")
reach = 100 * (1 - summary["screening_critical_error"]["single_conformer_error_gt_0.5"]["out_of_reach"]
               / summary["screening_critical_error"]["single_conformer_error_gt_0.5"]["n"])
ax.axvline(reach, color=INK2, lw=1, ls=(0, (1, 2)))
ax.text(reach + 1.5, 30, f"right of this line: {100 - reach:.0f}% of molecules\nwhose mean cannot move by 0.5 D\n"
        "(no at-risk molecule among them)", color=INK2, fontsize=7.5, va="top")
ax.plot([0, 100], [0, 100], color=MUTED, lw=1, ls=(0, (4, 3)))
ax.text(74, 68, "random order", color=MUTED, fontsize=7.5, rotation=36)
ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.13), ncol=2, frameon=False, fontsize=7.2, labelcolor=INK2)
used = pm.scr_gfn2_b973c.notna().to_numpy()
ax.set_xlim(0, 100)
ax.set_ylim(0, 102)
ax.set_xlabel("Molecules flagged for full ensemble treatment (%)")
ax.set_ylabel("At-risk molecules caught (%)")
ax.set_title(f"Cheap screen: which molecules need an ensemble?\nAt risk = single-conformer error > 0.5 D "
             f"({int(y[used].sum())} of {int(used.sum())} molecules)", loc="left", fontsize=9.5, color=INK)
save(fig, "fig3_screening")
print("figures written to", FIG)
