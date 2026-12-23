import json, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import healpy as hp
BETA = 369.82/299792.458
cmb = np.array(hp.ang2vec(264.021, 48.253, lonlat=True))
rcg = hp.Rotator(coord=["C","G"]).mat
def par_eq(D, ra, dec):
    v = rcg @ np.array(hp.ang2vec(ra, dec, lonlat=True)); return D*float(v@cmb)
bat = json.load(open("results_week7_battery.json"))["variants"]
cw = json.load(open("results_week7_catwise.json"))
tt = json.load(open("results_week7_tracer_template.json"))
ms = json.load(open("results_week7_more_surveys.json"))
zs = json.load(open("results_week7_zslices.json"))
w8 = json.load(open("results_week8.json"))["samples"]
rows = []
for lab, k in [("Gaia DR4 clean, |b|>40", "DR4|40|baseline"), ("Gaia DR4 clean, |b|>30", "DR4|30|baseline"),
               ("Quaia, |b|>40", "Quaia|40|baseline"), ("Quaia, |b|>30", "Quaia|30|baseline")]:
    rows.append((lab, bat[k]["R"], bat[k]["sR"], "C0"))
c0 = cw["fits"]["C0 CatWISE, linear ecliptic (Secrest-like)"]
rows.append(("CatWISE S21 (this work)", c0["D_par"]/cw["dkin"], c0["sD_par"]/cw["dkin"], "C2"))
for lab, D, sD, ra, de, K in [("CatWISE S22 (W25)", 15.1e-3, 1.6e-3, 141, -6, 2+1.90*2.07),
                              ("NVSS (W25)", 13.9e-3, 2.9e-3, 151, -9, 2+0.74*1.75),
                              ("RACS-low (W25)", 14.3e-3, 2.4e-3, 190, 3, 2+0.72*1.88)]:
    rows.append((lab, par_eq(D, ra, de)/(K*BETA), sD/(K*BETA), "C2" if "Cat" in lab else "C3"))
dk_nv = (2+0.74*1.75)*BETA
for lab, k in [("NVSS |b|>30, this work", "NVSS S>=15 mJy|no"), ("  + Gaia local-structure template", "NVSS S>=15 mJy|yes")]:
    rows.append((lab, tt[k]["D_par"]/dk_nv, tt[k]["sD_par"]/dk_nv, "C3"))
dk_ra = (2+0.72*1.88)*BETA
for lab, w in [("RACS-low |b|>30, this work", "raw"), ("  + Gaia local-structure template ", "corrected")]:
    rows.append((lab, w8["RACS-low"][w]["D_par"]/dk_ra, w8["RACS-low"][w]["sD_par"]/dk_ra, "C3"))
for k, lab in [("CatWISE S21|yes", "CatWISE S21 + Gaia template")]:
    rows.append((lab, tt[k]["D_par"]/((2+1.7*2.26)*BETA), tt[k]["sD_par"]/((2+1.7*2.26)*BETA), "C2"))
json.dump([(a, float(b), float(c)) for a, b, c, _ in rows], open("fig_rows.json", "w"), indent=1)

fig, ax = plt.subplots(1, 3, figsize=(15, 5.6), gridspec_kw={"width_ratios": [1.25, 1, 1]})
a = ax[0]
y = np.arange(len(rows))[::-1]
for yy, (lab, R, sR, c) in zip(y, rows):
    a.errorbar(R, yy, xerr=sR, fmt="o", color=c, ms=5, capsize=2)
a.set_yticks(y); a.set_yticklabels([r[0] for r in rows], fontsize=8)
a.axvline(1, color="k", lw=1); a.axvline(2, color="0.5", lw=1, ls="--")
a.set_xlabel("dipole along the CMB direction / motion-only expectation")
a.set_title("(a) Excess over the motion-only dipole", fontsize=10, loc="left")
a.text(1.05, y[0]+0.45, "motion only", fontsize=7); a.text(2.05, y[0]+0.45, "2x", fontsize=7, color="0.4"); a.set_xlim(-1.5, 6.5); a.set_ylim(y[-1]-0.6, y[0]+0.9)

b = ax[1]
f = np.array([0, 0.005, 0.01, 0.02, 0.05, 0.10])
inj = cw["injection"]
r21 = [cw["C1"]["CatWISE"]["r"]] + [inj[str(x)]["r"] for x in [0.005, 0.01, 0.02, 0.05, 0.1]]
b.plot(100*f, r21, "o-", color="C2", label="CatWISE S21 + injected local-structure sources")
s22 = ms["CatWISE S22 (W1<16.5)"]
r22 = [s22["survey"]["r"]] + [s22["injection"][str(x)]["r"] for x in [0.01, 0.02, 0.05, 0.1]]
b.plot(100*np.array([0, 0.01, 0.02, 0.05, 0.10]), r22, "s--", color="C2", mfc="w", label="CatWISE S22 + injected")
sd = cw["C1"]["CatWISE"]["null_sd"]
b.axhspan(-2*sd, 2*sd, color="0.85", label="null (rotated tracer), 2 sd")
b.axhline(ms["NVSS (S>=15 mJy)"]["survey"]["r"], color="C3", lw=2, label="NVSS, observed")
b.axhline(w8["RACS-low"]["C1 survey"]["r"], color="C3", lw=2, ls="--", label="RACS-low, observed")
b.axhline(cw["C1"]["DR4 not in Quaia (positive control)"]["r"], color="C1", lw=1.5, ls=":", label="Gaia DR4 galaxy-like group (control)")
b.set_xlabel("injected fraction of local-structure sources (%)")
b.set_ylabel("correlation with the Gaia DR4 galaxy map")
b.set_title("(b) Local-structure test with Gaia DR4", fontsize=10, loc="left")
b.legend(fontsize=7, loc="upper left", bbox_to_anchor=(0.0, 0.93)); b.set_ylim(-0.06, 0.45)

c = ax[2]
for nm, col, off in [("Quaia|30", "C1", -0.03), ("DR4 clean|30", "C0", 0.03)]:
    bins = zs[nm]["bins"]
    zm = np.array([s["zmean"] for s in bins])
    c.errorbar(zm+off, [1e3*s["D_par"] for s in bins], yerr=[1e3*s["sD_par"] for s in bins], fmt="o", color=col,
               label=nm.replace("|30", "") + ", |b|>30", capsize=2)
bins = zs["Quaia|30"]["bins"]; zm = np.array([s["zmean"] for s in bins])
c.plot(zm, [1e3*s["dkin"] for s in bins], "k-", label="motion only, with bin-edge term")
c.plot(zm, [1e3*BETA*(2+2*s["x"]) for s in bins], "k--", label="motion only, no bin-edge term")
c.axhline(0, color="0.7", lw=0.8)
c.set_xlabel("mean redshift of the slice"); c.set_ylabel("dipole along the CMB direction (10$^{-3}$)")
c.set_title("(c) Redshift slices", fontsize=10, loc="left"); c.set_ylim(-3, 40); c.legend(fontsize=7, loc="upper center", ncol=2)
plt.tight_layout()
plt.savefig("fig_note_summary.png", dpi=170)
for r in rows: print(f"{r[0]:40s} R = {r[1]:+.2f} +- {r[2]:.2f}")
