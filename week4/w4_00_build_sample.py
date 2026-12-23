"""WEEK 4, STEP 0 - build the frozen clean-sample table once.

All DR4 Gaia-CRF candidates (G < 20.5 as downloaded) with the columns the week-4 studies
need, plus `in_quaia` (0.5 arcsec match to Quaia G < 20.5). The clean sample of
PREREG_week4_clean_sample.md is: in_quaia AND phot_g_mean_mag < 20.0.

Run:  ~/venvs/dipole/bin/python w4_00_build_sample.py
Out:  data/dr4_crf_matched.csv.gz
"""
import glob
import os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.io import fits

W1 = os.path.join("..", "week1")
DR4_GLOB = os.path.join(W1, "data", "dr4", "chunk_*.csv.gz")
QUAIA205 = os.path.join(W1, "data", "quaia", "quaia_G20.5.fits")
MATCH_ARCSEC = 0.5
os.makedirs("data", exist_ok=True)

COLS = ["source_id", "ra", "dec", "l", "b", "phot_g_mean_mag", "bp_rp", "pmra", "pmdec",
        "pmra_error", "pmdec_error", "parallax", "parallax_error", "ruwe",
        "astrometric_matched_transits", "visibility_periods_used", "ecl_lat",
        "gaia_crf_source", "classlabel_dsc_joint", "classprob_dsc_combmod_quasar",
        "vari_best_class_name", "vari_agn_membership_score", "redshift_qsoc", "host_galaxy_flag"]


def unitvec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


files = sorted(glob.glob(DR4_GLOB))
head = pd.read_csv(files[0], nrows=2)
use = [c for c in COLS if c in head.columns]
d = pd.concat([pd.read_csv(f, usecols=use, low_memory=False) for f in files], ignore_index=True)
d = d[d.gaia_crf_source.astype(str).str.lower().isin(["true", "1", "t"])].reset_index(drop=True)
with fits.open(QUAIA205, memmap=True) as h:
    t = h[1].data
    tree = cKDTree(unitvec(np.asarray(t["ra"], float), np.asarray(t["dec"], float)))
dist, _ = tree.query(unitvec(d.ra.values, d.dec.values), k=1,
                     distance_upper_bound=np.radians(MATCH_ARCSEC / 3600) * 1.0001)
d["in_quaia"] = np.isfinite(dist)
d.to_csv(os.path.join("data", "dr4_crf_matched.csv.gz"), index=False, compression="gzip")
clean = d.in_quaia & (d.phot_g_mean_mag < 20.0)
print(f"DR4 CRF: {len(d):,}; in Quaia: {int(d.in_quaia.sum()):,}; clean sample (in Quaia, G<20): "
      f"{int(clean.sum()):,}; columns: {len(use)} (+ in_quaia)", flush=True)
