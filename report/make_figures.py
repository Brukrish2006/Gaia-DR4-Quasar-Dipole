"""Draw Figure 2 of the report from week12/results_week12_CD.json.

Figure 1 is week8/fig_note_summary_v2.png, drawn by week8/w8_02_summary_figure.py.
Run from the repository root:  python3 report/make_figures.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import chi2 as chi2dist

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
res = json.load(open(os.path.join(ROOT, "week12", "results_week12_CD.json")))
OUT = os.path.join(ROOT, "report", "figs")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.8, "font.family": "DejaVu Sans"})
RADIO, IR, GREY = "#c0392b", "#2e7d32", "#7f7f7f"

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw={"width_ratios": [1.05, 1]})

# (a) chi2 of each same-sky pair difference (3 dof)
order = ["NVSS-RACS-low", "NVSS-RACS-high", "RACS-low-RACS-high",
         "CatWISE S21-Gaia DR4 clean", "NVSS-LoTSS-DR2", "RACS-high-LoTSS-DR2"]
labels = {"NVSS-RACS-low": "NVSS − RACS-low", "NVSS-RACS-high": "NVSS − RACS-high",
          "RACS-low-RACS-high": "RACS-low − RACS-high", "CatWISE S21-Gaia DR4 clean": "CatWISE − Gaia DR4",
          "NVSS-LoTSS-DR2": "NVSS − LoTSS-DR2", "RACS-high-LoTSS-DR2": "RACS-high − LoTSS-DR2"}
y = list(range(len(order)))[::-1]
for yi, k in zip(y, order):
    p = res["pairs"][k]
    col = IR if "CatWISE" in k else RADIO
    ax1.barh(yi, p["chi2"], color=col, height=0.6)
    ax1.text(p["chi2"] + 0.4, yi, f"{p['cells']} cells", va="center", fontsize=7.5, color="0.25")
crit = chi2dist.ppf(0.99, 3)
ax1.axvline(crit, color="k", ls="--", lw=0.9)
ax1.text(crit + 0.3, len(order) - 0.45, "p = 0.01", fontsize=7.5)
ax1.set_yticks(y)
ax1.set_yticklabels([labels[k] for k in order])
ax1.set_xlabel("χ² of the count-dipole difference (3 dof)")
ax1.set_xlim(0, 27)
ax1.set_ylim(-0.6, len(order) - 0.2)
ax1.set_title("(a) Surveys of the same sky", loc="left", fontsize=9)

# (b) additive dipole with and without the measured calibration scatter
sets = [("primary", "Five\nsurveys"), ("variant 1 (+ RACS-high)", "Five +\nRACS-high"),
        ("variant 2 (no RACS-low)", "Five −\nRACS-low")]
for i, (key, lab) in enumerate(sets):
    for dx, cov, col, name in [(-0.14, "kappa only", GREY, "mock-scaled errors only"),
                               (+0.14, "kappa + nuisance (pre-registered)", "k",
                                "+ measured calibration scatter")]:
        f = res["fits"][f"{key}|{cov}"]
        ax2.errorbar(i + dx, 1e3 * f["r_amp"], yerr=1e3 * f["r_err"], fmt="o", color=col, ms=4,
                     capsize=2.5, lw=1.1, label=name if i == 0 else None)
ax2.axhline(0, color="0.6", lw=0.7)
ax2.set_xticks(range(len(sets)))
ax2.set_xticklabels([s[1] for s in sets])
ax2.set_xlim(-0.5, len(sets) - 0.5)
ax2.set_ylim(-6, 33)
ax2.set_ylabel("additive dipole |r| (10⁻³)")
ax2.set_title("(b) Joint fit: excess over our motion", loc="left", fontsize=9)
ax2.legend(fontsize=7, loc="upper left", frameon=False, handlelength=1.2)

fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, f"fig2_calibration.{ext}"), dpi=200)
print("saved", os.path.join(OUT, "fig2_calibration.pdf"))
