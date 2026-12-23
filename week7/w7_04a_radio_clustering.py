"""WEEK 7 D(i) helper: LCDM clustering dipole for radio-like samples (NVSS / RACS-low), bracketing the
unknown redshift distribution: n(z) ~ z^2 exp(-z / z_s) with mean z = 3 z_s from 0.4 to 1.2, and bias
b = 1.5, 2.0, 2.5 (constant) or 1.5 (1 + z)^0.5. The largest value is used as the generous radio number."""
import json
import numpy as np
from w7_theory import clustering_dipole
zg = np.linspace(1e-3, 6, 4000)
out = []
for zmean in [0.4, 0.6, 0.8, 1.0, 1.2]:
    zs = zmean / 3
    nz = zg ** 2 * np.exp(-zg / zs)
    for bl, bf in [("b=1.5", lambda z: 1.5 + 0 * z), ("b=2.0", lambda z: 2.0 + 0 * z), ("b=2.5", lambda z: 2.5 + 0 * z),
                   ("b=1.5(1+z)^0.5", lambda z: 1.5 * np.sqrt(1 + z))]:
        r = clustering_dipole(nz=nz, zgrid=zg, bias=bf)
        out.append({"zmean": zmean, "bias": bl, **r})
        print(f"mean z {zmean:.1f} {bl:16s} C1 {r['C1']:.2e}  D_rms {1e3 * r['D_rms']:.2f}e-3  one component {1e3 * r['sigma_component']:.2f}e-3", flush=True)
mx = max(o["sigma_component"] for o in out)
print(f"largest one-component sigma: {1e3 * mx:.2f}e-3", flush=True)
json.dump({"grid": out, "max_sigma_component": mx}, open("results_week7_radio_clustering.json", "w"), indent=1)
