"""WEEK 8, STEP 0 - convert the RACS-low DR1 VOTable to a compact file (no analysis).
Out: data/racs_low_dr1.npz (ra, dec, total_flux, peak_flux, noise, gal_lat)"""
import os
import numpy as np
from astropy.io.votable import parse_single_table
HERE = os.path.dirname(os.path.abspath(__file__))
fn = os.path.join(HERE, "..", "week7", "data", "catwise", "secrest+22_accepted", "vlass_racs", "reference",
                  "RACS_DR1_Sources_GalacticCut_v2021_08.xml")
t = parse_single_table(fn, columns=["RA", "Dec", "Total_flux_Source", "Peak_flux", "Noise", "Gal_lat"]).array
out = {k: np.asarray(t[c], float) for k, c in [("ra", "RA"), ("dec", "Dec"), ("total_flux", "Total_flux_Source"),
                                                ("peak_flux", "Peak_flux"), ("noise", "Noise"), ("gal_lat", "Gal_lat")]}
np.savez(os.path.join(HERE, "data", "racs_low_dr1.npz"), **out)
print(f"RACS-low DR1: {len(out['ra']):,} sources written", flush=True)
