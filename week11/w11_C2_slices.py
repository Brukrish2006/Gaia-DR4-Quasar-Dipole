"""WEEK 11 C2 (pre-registered): the week-10 B4 slice fit repeated with Quaia's bin-edge response measured with DESI
redshifts (results_week11_C.json), beside the SDSS-based one. Primary 4-bin binning only.
Out: results_week11_C2.json, appended to results_week11_C.md"""
import os
import json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
W10 = os.path.join(HERE, "..", "week10")
src = open(os.path.join(W10, "w10_02_slices.py")).read()
head = src.split("OUT = {\"specz\"")[0]
head = head.replace('BINNINGS = {"primary (4 bins, week 7)": make_edges(4), "secondary (6 bins)": make_edges(6)}',
                    'BINNINGS = {"primary (4 bins, week 7)": make_edges(4)}')
head = head.replace('HERE = os.path.dirname(os.path.abspath(__file__))', f'HERE = "{W10}"')
exec(compile(head, "w10_02_head", "exec"))
C = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_week11_C.json")))["C2"]["edges"]
e = BINNINGS["primary (4 bins, week 7)"]
nb = 4
d = np.array([RES[("primary (4 bins, week 7)", b)][0] for b in range(nb)])
arr = np.array([np.concatenate([RES[("primary (4 bins, week 7)", b)][1][rr] for b in range(nb)]) for rr in REGS])
Cv = jk_cov(arr, KAPPA)
hart = (len(REGS) - 12 - 2) / (len(REGS) - 1)
W = hart * np.linalg.inv(Cv)
out = {}
CF0 = dict(CF)
for lab, cmap in [("SDSS response", CF0), ("DESI response", {min(CF0.keys(), key=lambda e0: abs(e0 - float(k))): v["c_desi"] for k, v in C.items()})]:
    CF.clear()
    CF.update({round(z, 6): c for z, c in cmap.items()})
    kt = kin_terms(e, True)
    Kb = np.array([q["K"] for q in kt])
    y = (d - BETA * Kb[:, None] * CMB_VEC[None, :]).ravel()
    Aa = np.vstack([k * np.eye(3) for k in Kb])
    Ab = np.vstack([np.eye(3) for _ in Kb])
    ca = gls(y, Aa, W)[0] if "gls" in dir() else None
    def g(A):
        F = A.T @ W @ A
        th = np.linalg.solve(F, A.T @ W @ y)
        r = y - A @ th
        return float(r @ W @ r)
    out[lab] = {"K_b": Kb.tolist(), "chi2_Sa": g(Aa), "chi2_Sb": g(Ab), "chi2_S0": float(y @ W @ y), "delta_b_minus_a": g(Ab) - g(Aa)}
    print(lab, out[lab])
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_week11_C2.json"), "w"), indent=1)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_week11_C.md"), "a") as f:
    f.write("\n## C2: slice fit with the DESI-based response (pre-registered)\n\n| response | K_b | chi2 S0 | chi2 Sa | chi2 Sb | chi2(Sb) - chi2(Sa) |\n|---|---|---|---|---|---|\n")
    for lab, r in out.items():
        f.write(f"| {lab} | " + ", ".join(f"{k:+.2f}" for k in r["K_b"]) + f" | {r['chi2_S0']:.1f} | {r['chi2_Sa']:.1f} | {r['chi2_Sb']:.1f} | {r['delta_b_minus_a']:+.1f} |\n")
