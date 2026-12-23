"""WEEK 12 B control - NOT pre-registered (written 24 Dec 2026 ~00:00 IST after reading B).
B1 compared the 25-arcsec RACS-mid catalogue (Dec < 30 only) with NVSS, while the native-resolution comparison used
Dec < 49. To tell resolution from sky region, repeat the native-resolution (brightness-scaled) comparison restricted
to Dec < 30, and the 25-arcsec one on exactly the same cells."""
import os
import sys
import json
import numpy as np
import healpy as hp
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "w12_B_racsmid.py")).read()
head = src.split("OUT = {}")[0]
head = head.replace('SAMP["RACS-mid merged 45 arcsec"] = new_radio_sample(merged, 49.0)', '')
head = head.replace('for nm in ["RACS-mid scaled", "RACS-mid 25 arcsec", "RACS-mid merged 45 arcsec"]:', 'for nm in ["RACS-mid scaled", "RACS-mid 25 arcsec"]:')
exec(compile(head, "w12_B_head", "exec"))
SAMP["RACS-mid scaled, Dec < 30"] = new_radio_sample(mid, 30.0)
HI["RACS-mid scaled, Dec < 30"] = hp.ud_grade(SAMP["RACS-mid scaled, Dec < 30"]["hires256"], 1024)
common = HI["RACS-mid 25 arcsec"] * HI["RACS-mid scaled, Dec < 30"]
HI["RACS-mid 25 arcsec"] = HI["RACS-mid 25 arcsec"] * common
HI["RACS-mid scaled, Dec < 30"] = HI["RACS-mid scaled, Dec < 30"] * common
OUT = {}
for a in ["RACS-mid scaled, Dec < 30", "RACS-mid 25 arcsec"]:
    r, keep, cnts = same_sky(a, "NVSS")
    OUT[a] = r
    print(f"{a} minus NVSS (identical cells, Dec < 30): cells {r['cells']}, difference along CMB {1e3 * r['diff_par']:+.1f} +- "
          f"{1e3 * r['s_diff_par']:.1f}, 3-vector p {r['p']:.2g}", flush=True)
json.dump(OUT, open(os.path.join(HERE, "results_week12_B_control.json"), "w"), indent=1, default=float)
with open(os.path.join(HERE, "results_week12_B.md"), "a") as f:
    f.write("\n## Control (not pre-registered): native against 25-arcsec resolution on identical cells, Dec < 30\n\n")
    for a, r in OUT.items():
        f.write(f"- {a} minus NVSS: {r['cells']} cells, difference along CMB {1e3 * r['diff_par']:+.1f} +- {1e3 * r['s_diff_par']:.1f} "
                f"(1e-3), 3-vector p = {r['p']:.2g}\n")
