"""WEEK 4, STEP 1 - who are the DR4 reference-frame quasars that Quaia did not find?

Descriptive comparison, no dipole fits (PREREG_week4_clean_sample.md section 2).
G < 20, |b| > 30. Compares in_quaia with not_in_quaia, maps the not-in-Quaia fraction on
the sky (this shows where the ALL-CRF excess comes from, not the clean sample's dipole),
and plots counts against declination and ecliptic latitude.

Run:  ~/venvs/dipole/bin/python w4_01_contamination.py
Out:  results_week4_contamination.md, fig_week4_contamination.png, fig_week4_fraction_map.png
"""
import os
import numpy as np
import pandas as pd
import healpy as hp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = pd.read_csv(os.path.join("data", "dr4_crf_matched.csv.gz"), low_memory=False)
d = d[(d.phot_g_mean_mag < 20.0) & (d.b.abs() > 30)].copy()
d["pm_sig"] = np.hypot(d.pmra / d.pmra_error, d.pmdec / d.pmdec_error)
d["plx_sig"] = d.parallax / d.parallax_error
d["dsc_quasar"] = d.classlabel_dsc_joint.astype(str) == "quasar"
d["dsc_galaxy"] = d.classlabel_dsc_joint.astype(str) == "galaxy"
d["vari_agn"] = d.vari_best_class_name.astype(str).str.upper() == "AGN"
d["vari_none"] = d.vari_best_class_name.isna()
d["has_z"] = pd.to_numeric(d.redshift_qsoc, errors="coerce").notna()
_hf = d["host_galaxy_flag"] if "host_galaxy_flag" in d else pd.Series(0, index=d.index)
d["host_flag"] = pd.to_numeric(_hf, errors="coerce").fillna(0) > 0
A, B = d[d.in_quaia], d[~d.in_quaia]
L = ["# Week 4: the DR4 reference-frame quasars that Quaia did not find", "",
     f"G < 20, |b| > 30. In Quaia: {len(A):,}; not in Quaia: {len(B):,} ({100 * len(B) / len(d):.1f}%).", "",
     "| property | in Quaia | not in Quaia |", "|---|---|---|"]


def q(s, p):
    s = pd.to_numeric(s, errors="coerce").dropna()
    return np.quantile(s, p) if len(s) else np.nan


rows = [("median G", lambda x: f"{q(x.phot_g_mean_mag, 0.5):.2f}"),
        ("median BP-RP", lambda x: f"{q(x.bp_rp, 0.5):.2f}"),
        ("BP-RP 10-90%", lambda x: f"{q(x.bp_rp, 0.1):.2f} to {q(x.bp_rp, 0.9):.2f}"),
        ("median proper-motion significance", lambda x: f"{q(x.pm_sig, 0.5):.2f}"),
        ("proper-motion significance > 3", lambda x: f"{100 * np.mean(x.pm_sig > 3):.1f}%"),
        ("median parallax significance", lambda x: f"{q(x.plx_sig, 0.5):+.2f}"),
        ("parallax significance > 3", lambda x: f"{100 * np.mean(x.plx_sig > 3):.1f}%"),
        ("median RUWE", lambda x: f"{q(x.ruwe, 0.5):.3f}"),
        ("RUWE > 1.4", lambda x: f"{100 * np.mean(pd.to_numeric(x.ruwe, errors='coerce') > 1.4):.1f}%"),
        ("median matched transits", lambda x: f"{q(x.astrometric_matched_transits, 0.5):.0f}"),
        ("colour classifier says quasar", lambda x: f"{100 * x.dsc_quasar.mean():.1f}%"),
        ("colour classifier says galaxy", lambda x: f"{100 * x.dsc_galaxy.mean():.1f}%"),
        ("variability class AGN", lambda x: f"{100 * x.vari_agn.mean():.1f}%"),
        ("no variability class", lambda x: f"{100 * x.vari_none.mean():.1f}%"),
        ("has a QSOC redshift", lambda x: f"{100 * x.has_z.mean():.1f}%"),
        ("host galaxy flagged", lambda x: f"{100 * x.host_flag.mean():.1f}%")]
for name, fn in rows:
    a, b = fn(A), fn(B)
    L.append(f"| {name} | {a} | {b} |")
    print(f"  {name:36s} in Quaia {a:>16s}   not in Quaia {b:>16s}", flush=True)

# sky map of the not-in-Quaia fraction (galactic, NSIDE 16)
ns = 16
pa = hp.ang2pix(ns, d.l.values, d.b.values, lonlat=True)
na = np.bincount(pa, minlength=hp.nside2npix(ns)).astype(float)
nb = np.bincount(pa[~d.in_quaia.values], minlength=hp.nside2npix(ns)).astype(float)
frac = np.where(na >= 20, nb / np.maximum(na, 1), hp.UNSEEN)
hp.mollview(frac, title="Fraction of DR4 CRF quasars (G<20) NOT in Quaia, galactic", unit="fraction",
            min=0, max=np.percentile(frac[frac != hp.UNSEEN], 98), cmap="magma")
hp.graticule(dpar=30, dmer=60, alpha=0.4)
plt.savefig("fig_week4_fraction_map.png", dpi=120, bbox_inches="tight")
plt.close("all")

fig, ax = plt.subplots(2, 3, figsize=(15, 8))
for a_, col, rng, lab in [(ax[0, 0], "phot_g_mean_mag", (17, 20), "G"), (ax[0, 1], "bp_rp", (-0.5, 2.5), "BP-RP"),
                          (ax[0, 2], "pm_sig", (0, 6), "proper-motion significance"),
                          (ax[1, 0], "plx_sig", (-5, 5), "parallax significance")]:
    for sub, nm in [(A, "in Quaia"), (B, "not in Quaia")]:
        a_.hist(pd.to_numeric(sub[col], errors="coerce").dropna().clip(*rng), bins=60, range=rng,
                density=True, histtype="step", lw=1.5, label=nm)
    a_.set_xlabel(lab)
    a_.legend(fontsize=8)
for a_, col, lab in [(ax[1, 1], "dec", "declination (deg)"), (ax[1, 2], "ecl_lat", "ecliptic latitude (deg)")]:
    if col not in d:
        a_.set_visible(False)
        continue
    edges = np.linspace(-90, 90, 37)
    ha, _ = np.histogram(A[col], edges)
    hb, _ = np.histogram(B[col], edges)
    c = 0.5 * (edges[1:] + edges[:-1])
    a_.plot(c, hb / np.maximum(ha + hb, 1), "o-", ms=3)
    a_.set_xlabel(lab)
    a_.set_ylabel("fraction not in Quaia")
fig.tight_layout()
fig.savefig("fig_week4_contamination.png", dpi=110)

# simple numbers from the declination and ecliptic profiles
for col in ["dec", "ecl_lat"]:
    if col in d:
        north = (B[col] > 0).mean()
        north_all = (d[col] > 0).mean()
        L.append("")
        L.append(f"Share with {col} > 0: not in Quaia {100 * north:.1f}%, all CRF {100 * north_all:.1f}%.")
with open("results_week4_contamination.md", "w") as f:
    f.write("\n".join(L) + "\n")
print("Wrote results_week4_contamination.md, fig_week4_contamination.png, fig_week4_fraction_map.png")
