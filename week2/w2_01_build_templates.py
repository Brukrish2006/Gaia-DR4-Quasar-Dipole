"""WEEK 2, STEP 1 - build the "cleaning" maps (templates).

Plain words: each template is a sky map of something that can make Gaia find more or
fewer quasars for reasons that have nothing to do with cosmology.
  dust        - Milky Way dust dims and reddens quasars (SFD E(B-V), Quaia's map)
  stars       - crowded star fields confuse detection (Gaia star density, Quaia's map)
  m10, unwise, unwisescan - Quaia's depth and WISE maps (Quaia method check; m10 is also
                a DR4 robustness variant)
  scan_transits / scan_nobs / scan_vpu - how often Gaia DR4 looked at each patch: the mean
                over the DR4 candidates we downloaded, per cell

All maps are kept in EQUATORIAL HEALPix cells (NSIDE 64, RING), the frame Quaia's maps
are stored in, so no map is ever re-gridded. (A test on fake skies showed that converting
the maps to galactic cells blurs them by about one cell and leaves a false dipole.)
The galactic-latitude masks are applied using each equatorial cell's galactic position.

Run:  ~/venvs/dipole/bin/python w2_01_build_templates.py
Out:  data/templates_eq_nside64.npz, fig_templates.png
"""
import glob
import os
import numpy as np
import healpy as hp
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

NSIDE = 64
NSIDE_FILL = 16          # cells with < MIN_SRC candidates take this coarser cell's mean
MIN_SRC = 5
W1 = os.path.join("..", "week1")
QUAIA_TPL = os.path.join(W1, "data", "quaia", "templates", "selection_function_template_maps")
DR4_GLOB = os.path.join(W1, "data", "dr4", "chunk_*.csv.gz")
OUT = os.path.join("data", "templates_eq_nside64.npz")
os.makedirs("data", exist_ok=True)

NPIX = hp.nside2npix(NSIDE)
th_c, ph_c = hp.pix2ang(NSIDE, np.arange(NPIX))                    # equatorial cell centres
tg, pg = hp.Rotator(coord=["C", "G"])(th_c, ph_c)
GAL_B = 90.0 - np.degrees(tg)                                       # galactic b of each cell


def say(s):
    print(s, flush=True)


tpl = {}
for name in ["dust", "stars", "m10", "unwise", "unwisescan", "mcs"]:
    tpl[name] = np.load(os.path.join(QUAIA_TPL, f"map_{name}_NSIDE64.npy")).astype(float)
    say(f"{name:11s} (Quaia, equatorial): range {np.nanmin(tpl[name]):.3g} .. {np.nanmax(tpl[name]):.3g}")
for name in ["dust", "stars"]:
    r = np.corrcoef(np.log10(tpl[name]), -np.abs(GAL_B))[0, 1]
    say(f"  check: corr(log {name}, -|b|) = {r:+.2f} (should be clearly positive)")

files = sorted(glob.glob(DR4_GLOB))
say(f"reading {len(files)} DR4 pieces for scan coverage ...")
cols = ["ra", "dec", "phot_g_mean_mag", "astrometric_matched_transits", "phot_g_n_obs",
        "visibility_periods_used"]
df = pd.concat([pd.read_csv(f, usecols=cols) for f in files], ignore_index=True)
df = df[df.phot_g_mean_mag < 20.5]
pix = hp.ang2pix(NSIDE, df.ra.values, df.dec.values, lonlat=True)
pix16 = hp.ang2pix(NSIDE_FILL, df.ra.values, df.dec.values, lonlat=True)
up16 = hp.ang2pix(NSIDE_FILL, th_c, ph_c)
for name, col in [("scan_transits", "astrometric_matched_transits"),
                  ("scan_nobs", "phot_g_n_obs"), ("scan_vpu", "visibility_periods_used")]:
    v = pd.to_numeric(df[col], errors="coerce").values
    ok = np.isfinite(v) & (v > 0)
    s = np.bincount(pix[ok], weights=v[ok], minlength=NPIX)
    c = np.bincount(pix[ok], minlength=NPIX)
    s16 = np.bincount(pix16[ok], weights=v[ok], minlength=hp.nside2npix(NSIDE_FILL))
    c16 = np.bincount(pix16[ok], minlength=hp.nside2npix(NSIDE_FILL))
    mean = np.where(c >= MIN_SRC, s / np.maximum(c, 1), np.nan)
    coarse = np.where(c16 > 0, s16 / np.maximum(c16, 1), np.nan)[up16]
    tpl[name] = np.where(np.isfinite(mean), mean, coarse)
    say(f"{name:14s}: {int((c < MIN_SRC).sum())} cells filled from NSIDE {NSIDE_FILL}; "
        f"range {np.nanmin(tpl[name]):.3g} .. {np.nanmax(tpl[name]):.3g}; "
        f"undefined {int((~np.isfinite(tpl[name])).sum())}")

tpl["frame"] = np.array("C")
np.savez_compressed(OUT, **tpl)
say(f"saved {OUT} (equatorial cells)")

use = ["dust", "stars", "scan_transits", "scan_nobs", "m10"]
hi = np.abs(GAL_B) > 30
X = np.array([np.log10(tpl[k][hi]) if k != "m10" else tpl[k][hi] for k in use])
ok = np.all(np.isfinite(X), axis=0)
C = np.corrcoef(X[:, ok])
say("correlations at |b| > 30 (log values):")
say("               " + " ".join(f"{k[:9]:>9s}" for k in use))
for i, k in enumerate(use):
    say(f"  {k:13s}" + " ".join(f"{C[i, j]:9.2f}" for j in range(len(use))))

fig = plt.figure(figsize=(12, 7))
for i, (k, title) in enumerate([("dust", "log10 dust E(B-V)"), ("stars", "log10 star density"),
                                ("scan_transits", "log10 DR4 mean matched transits"),
                                ("m10", "Quaia m10 depth (DR3)")]):
    m = np.log10(tpl[k]) if k != "m10" else tpl[k].copy()
    m[~np.isfinite(m)] = hp.UNSEEN
    good = m[m != hp.UNSEEN]
    hp.mollview(m, fig=fig.number, sub=(2, 2, i + 1), title=title + " (shown in galactic)",
                coord=["C", "G"], cmap="viridis", min=np.percentile(good, 2), max=np.percentile(good, 98))
plt.savefig("fig_templates.png", dpi=110, bbox_inches="tight")
say("saved fig_templates.png")
