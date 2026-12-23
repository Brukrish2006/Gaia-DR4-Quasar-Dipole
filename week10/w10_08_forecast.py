"""WEEK 10 post hoc forecast (NOT pre-registered; 23 Dec 2026 22:38 IST).

How much larger a tomographic quasar sample would need to be for the K lever of the redshift-bin edge term to tell
R2a from R2b. Uses the primary 4-bin Quaia slices (week-7 pipeline; covariance from the joint jackknife, with and without
kappa = 1.70) and the corrected K_b of B3. Truth assumed: R2b with r = the joint r of the four independent surveys
(P6: 13.6e-3 towards (214, 10)). Expected delta chi2 between the best Sa fit and the truth, for shot-noise-limited
scaling (delta chi2 proportional to N).
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import json
import numpy as np
import healpy as hp
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "w10_02_slices.py")).read()
head = src.split("OUT = {\"specz\"")[0]
head = head.replace('BINNINGS = {"primary (4 bins, week 7)": make_edges(4), "secondary (6 bins)": make_edges(6)}',
                    'BINNINGS = {"primary (4 bins, week 7)": make_edges(4)}')
exec(compile(head, "w10_02_head", "exec"))
J = json.load(open(os.path.join(HERE, "results_week10_posthoc_correct.json")))["joint"]["primary without RACS-mid1 (independent surveys)"]
r_true = J["M3_r"][0] * lbvec(J["M3_r"][1], J["M3_r"][2])
e = BINNINGS["primary (4 bins, week 7)"]
nb = 4
arr = np.array([np.concatenate([RES[("primary (4 bins, week 7)", b)][1][rr] for b in range(nb)]) for rr in REGS])
kt = kin_terms(e, True)
Kb = np.array([q["K"] for q in kt])
Aa = np.vstack([k * np.eye(3) for k in Kb])
Ab = np.vstack([np.eye(3) for _ in Kb])
OUT = {"r_true": r_true.tolist(), "K_b": Kb.tolist()}
for lab, kap in [("kappa 1.70", KAPPA), ("kappa 1", 1.0)]:
    C = jk_cov(arr, kap)
    W = (len(REGS) - 12 - 2) / (len(REGS) - 1) * np.linalg.inv(C)
    y = Ab @ r_true
    F = Aa.T @ W @ Aa
    dv = np.linalg.solve(F, Aa.T @ W @ y)
    res = y - Aa @ dv
    d2 = float(res @ W @ res)
    OUT[lab] = {"expected_delta_chi2": d2, "N_factor_2sigma": 4 / d2, "N_factor_3sigma": 9 / d2}
    print(f"{lab}: expected delta chi2 (Sa misfit if R2b true) = {d2:.2f}; sample must be {4 / d2:.0f}x larger for 2 sigma, "
          f"{9 / d2:.0f}x for 3 sigma")
json.dump(OUT, open(os.path.join(HERE, "results_week10_forecast.json"), "w"), indent=1)
