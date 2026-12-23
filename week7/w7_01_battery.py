"""WEEK 7, PART A - error battery (PREREG_week7.md section A; tag prereg-week7).

Every variant is fitted on the full sky cut and on each delete-one NSIDE-4 region, so the
difference to its baseline can be jackknifed on the same regions (x kappa = 1.70).
A13 (diagnostic): where the residual large-scale power lives.

Run (background):  nohup ~/venvs/dipole/bin/python w7_01_battery.py > battery_run.log 2>&1 &
Out: results_week7_battery.md, results_week7_battery.json, fig_week7_battery.png
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import time
import multiprocessing as mp
import numpy as np
import healpy as hp
import pandas as pd
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "week2"))
sys.path.insert(0, HERE)
from dipolefit import (NPIX, GAL_B, ECL_LAT, BETA, geo_mask, design, _z, _bspline_cols,  # noqa: E402
                       features, gbm_rate, count_slope_x, template_values)
from w7_lib import harm_basis, fit_multi, jk_cov, summarise  # noqa: E402

FAST = os.environ.get("W7_FAST") == "1"
TPL = dict(np.load(os.path.join(HERE, "..", "week2", "data", "templates_eq_nside64.npz")))
KAPPA = json.load(open(os.path.join(HERE, "..", "week5", "results_week5_errors.json")))["models"]["conservative"]["kappa"]
REG = hp.ang2pix(4, *hp.pix2ang(64, np.arange(NPIX)))
REGS_ALL = np.unique(REG[geo_mask(20)])
NPROC = min(22, os.cpu_count() or 1)
SPEC_DR4 = [("dust", "log"), ("stars", "log"), ("scan_transits", "log")]
SPEC_Q = [("dust", "log"), ("stars", "log"), ("m10", "lin"), ("unwise", "log"), ("unwisescan", "log")]
MB = {0: None, 2: harm_basis(2), 3: harm_basis(3)}
T0 = time.time()


def say(s=""):
    print(f"[{time.time() - T0:7.0f}s] {s}", flush=True)


# ------------------------------------ samples ------------------------------------------
d = pd.read_csv(os.path.join(HERE, "..", "week4", "data", "dr4_crf_matched.csv.gz"),
                usecols=["source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "parallax", "parallax_error",
                         "pmra", "pmdec", "pmra_error", "pmdec_error", "ruwe", "in_quaia"])
d = d[(d.phot_g_mean_mag < 20.0) & d.in_quaia.astype(bool)].reset_index(drop=True)
galc = pd.read_csv(os.path.join(HERE, "..", "week5", "data", "crf_in_galaxy_candidates.csv.gz"), usecols=["source_id"])
with np.errstate(divide="ignore", invalid="ignore"):
    pmchi = ((d.pmra / d.pmra_error) ** 2 + (d.pmdec / d.pmdec_error) ** 2).values
    plxs = np.abs(d.parallax / d.parallax_error).values
SAMPLES = {"DR4": {"pix": hp.ang2pix(64, d.ra.values, d.dec.values, lonlat=True),
                   "g": d.phot_g_mean_mag.values, "col": d.bp_rp.values,
                   "star_ok": (plxs < 3) & (pmchi < 11.8), "ruwe_ok": d.ruwe.values < 1.4,
                   "nogal": ~d.source_id.isin(galc.source_id).values, "spec": SPEC_DR4}}
with fits.open(os.path.join(HERE, "..", "week1", "data", "quaia", "quaia_G20.0.fits"), memmap=True) as h:
    t = h[1].data
    qg = np.asarray(t["phot_g_mean_mag"], float)
    s = qg < 20.0
    with np.errstate(divide="ignore", invalid="ignore"):
        qpm = (np.asarray(t["pmra"], float) / np.asarray(t["pmra_error"], float)) ** 2 + \
              (np.asarray(t["pmdec"], float) / np.asarray(t["pmdec_error"], float)) ** 2
    SAMPLES["Quaia"] = {"pix": hp.ang2pix(64, np.asarray(t["ra"], float)[s], np.asarray(t["dec"], float)[s], lonlat=True),
                        "g": qg[s], "col": (np.asarray(t["phot_bp_mean_mag"], float) - np.asarray(t["phot_rp_mean_mag"], float))[s],
                        "star_ok": (qpm < 11.8)[s], "spec": SPEC_Q}
for nm, S in SAMPLES.items():
    S["n"] = len(S["pix"])
    S["med_col"] = float(np.nanmedian(S["col"]))
    S["red"] = S["col"] > S["med_col"]
    S["blue"] = S["col"] <= S["med_col"]
    S["bright"] = S["g"] < 19.5
    S["faint"] = S["g"] >= 19.5
    say(f"{nm}: {S['n']:,} sources; median colour {S['med_col']:.3f}")

# ------------------------------------ variants -----------------------------------------
VARS = []


def add(name, sample, bcut, base, **kw):
    VARS.append(dict(name=name, sample=sample, bcut=bcut, base=base, **kw))


for smp in ["DR4", "Quaia"]:
    for bc in [40, 30]:
        tag = f"{smp}|{bc}"
        add(f"{tag}|baseline", smp, bc, None)
        add(f"{tag}|A1 ecliptic template", smp, bc, f"{tag}|baseline", ecl=True)
        add(f"{tag}|A2 free quadrupole", smp, bc, f"{tag}|baseline", lq=2)
        add(f"{tag}|A3 free quadrupole+octupole", smp, bc, f"{tag}|baseline", lq=3)
        add(f"{tag}|A5 ecliptic poles masked", smp, bc, f"{tag}|baseline", eclpole=True)
        add(f"{tag}|A7 GBM pipeline A", smp, bc, f"{tag}|baseline", gbm=True)
        add(f"{tag}|A8 star veto", smp, bc, f"{tag}|baseline", sub="star_ok")
        add(f"{tag}|A10 bright G<19.5", smp, bc, None, sub="bright", band="bright")
        add(f"{tag}|A10 faint 19.5-20", smp, bc, None, sub="faint", band="faint")
        add(f"{tag}|A11 blue half", smp, bc, None, sub="blue")
        add(f"{tag}|A11 red half", smp, bc, None, sub="red")
        if smp == "DR4":
            add(f"{tag}|A6 scan_nobs", smp, bc, f"{tag}|baseline", spec=[("dust", "log"), ("stars", "log"), ("scan_nobs", "log")])
            add(f"{tag}|A6 scan_vpu", smp, bc, f"{tag}|baseline", spec=[("dust", "log"), ("stars", "log"), ("scan_vpu", "log")])
            add(f"{tag}|A6 all scan templates", smp, bc, f"{tag}|baseline",
                spec=[("dust", "log"), ("stars", "log"), ("scan_transits", "log"), ("scan_nobs", "log"), ("scan_vpu", "log")])
            add(f"{tag}|A9 RUWE<1.4", smp, bc, f"{tag}|baseline", sub="ruwe_ok")
            add(f"{tag}|A12 no galaxy candidates", smp, bc, f"{tag}|baseline", sub="nogal")
    for bc in [20, 25, 35, 45, 50]:
        add(f"{smp}|{bc}|A4 mask |b|>{bc}", smp, bc, f"{smp}|40|baseline")
if FAST:
    VARS = [v for v in VARS if v["bcut"] == 40][:4]


def xkin(S, sub, band):
    g, p = S["g"], S["pix"]
    hi = np.abs(GAL_B[p]) > 30
    if band == "bright":
        return count_slope_x(g[hi], 19.5)
    if band == "faint":
        x20, x195 = count_slope_x(g[hi], 20.0), count_slope_x(g[hi], 19.5)
        n20, n195 = (g[hi] < 20.0).sum(), (g[hi] < 19.5).sum()
        return (x20 * n20 - x195 * n195) / (n20 - n195)
    return count_slope_x(g[sub & hi], 20.0)


def job(v):
    S = SAMPLES[v["sample"]]
    sub = np.ones(S["n"], bool) if v.get("sub") is None else S[v["sub"]]
    C = np.bincount(S["pix"][sub], minlength=NPIX).astype(float)
    spec = v.get("spec", S["spec"])
    keep0 = geo_mask(v["bcut"])
    if v.get("eclpole"):
        keep0 &= np.abs(ECL_LAT) <= 60
    extra = _bspline_cols(_z(np.abs(ECL_LAT), keep0), keep0) if v.get("ecl") else None
    X, k = design(TPL, spec, keep0, "L4", extra=extra)
    M = MB[v.get("lq", 0)]
    off = None
    if v.get("gbm"):
        F = features(TPL, spec)
        cells = (C > 0) & np.all(np.isfinite(F), axis=1)
        Sr = gbm_rate(C, cells, F)
        k = k & np.isfinite(Sr) & (Sr > 0)
        off = np.log(np.where(np.isfinite(Sr) & (Sr > 0), Sr, 1.0))
        X = None
    r = fit_multi(C, k, X, off, M)
    jk, own = {}, []
    for rr in REGS_ALL:
        if (k & (REG == rr)).any():
            jk[int(rr)] = fit_multi(C, k & (REG != rr), X, off, M)["d"]
            own.append(int(rr))
        else:
            jk[int(rr)] = r["d"]
    x = xkin(S, sub, v.get("band"))
    return v["name"], {"d": r["d"], "jk": jk, "own": own, "x": x, "dkin": (2 + 2 * x) * BETA,
                       "nsrc": r["nsrc"], "npix": r["npix"], "lam": r["lam"] if v["name"] == "DR4|40|baseline" else None,
                       "k": k if v["name"] == "DR4|40|baseline" else None, "C": C if v["name"] == "DR4|40|baseline" else None,
                       "X": X if v["name"] == "DR4|40|baseline" else None}


say(f"{len(VARS)} variants, {len(REGS_ALL)} jackknife regions, {NPROC} processes")
order = sorted(VARS, key=lambda v: -({3: 3, 2: 2}.get(v.get("lq", 0), 1) + (v["bcut"] <= 30)))
with mp.get_context("fork").Pool(NPROC) as pool:
    OUT = {}
    for name, res in pool.imap_unordered(job, order):
        OUT[name] = res
        say(f"done {name}")

# ------------------------------------ comparisons --------------------------------------
REC = {}
for v in VARS:
    o = OUT[v["name"]]
    own = np.array([o["jk"][r] for r in o["own"]])
    cov = jk_cov(own, KAPPA)
    rec = summarise(o["d"], cov, o["dkin"])
    rec.update({"x": o["x"], "nsrc": o["nsrc"], "npix": o["npix"]})
    if v["base"]:
        b = OUT[v["base"]]
        dd = o["d"] - b["d"]
        arr = np.array([o["jk"][r] - b["jk"][r] for r in REGS_ALL])
        cd = jk_cov(arr, KAPPA)
        from dipolefit import CMB_VEC
        chi2 = float(dd @ np.linalg.solve(cd, dd))
        dpar = float(dd @ CMB_VEC)
        spar = float(np.sqrt(CMB_VEC @ cd @ CMB_VEC))
        rec.update({"delta_chi2": chi2, "delta_par": dpar, "delta_par_sig": dpar / spar,
                    "flag": bool(chi2 > 11.3 or abs(dpar / spar) > 2)})
    REC[v["name"]] = rec
    say(f"{v['name']:45s} D {1e3 * rec['D']:5.1f}+-{1e3 * rec['sD']:4.1f} (l,b)=({rec['l']:5.1f},{rec['b']:5.1f}) "
        f"ang {rec['angle_cmb']:5.1f}  R {rec['R']:+.2f}+-{rec['sR']:.2f}"
        + (f"  chi2 {rec['delta_chi2']:5.1f} dpar {rec['delta_par_sig']:+.1f}s {'FLAG' if rec['flag'] else ''}" if v["base"] else ""))

PAIRS = {}
from dipolefit import CMB_VEC  # noqa: E402
for smp in ["DR4", "Quaia"]:
    for bc in [40, 30]:
        for a, bname, lab in [("A10 bright G<19.5", "A10 faint 19.5-20", "A10 magnitude halves"),
                              ("A11 blue half", "A11 red half", "A11 colour halves")]:
            n1, n2 = f"{smp}|{bc}|{a}", f"{smp}|{bc}|{bname}"
            if n1 not in OUT or n2 not in OUT:
                continue
            o1, o2 = OUT[n1], OUT[n2]
            R1, R2 = (o1["d"] @ CMB_VEC) / o1["dkin"], (o2["d"] @ CMB_VEC) / o2["dkin"]
            arr = np.array([(o1["jk"][r] @ CMB_VEC) / o1["dkin"] - (o2["jk"][r] @ CMB_VEC) / o2["dkin"] for r in REGS_ALL])
            sd = float(np.sqrt(jk_cov(arr[:, None], KAPPA)[0, 0]))
            PAIRS[f"{smp}|{bc}|{lab}"] = {"R1": float(R1), "R2": float(R2), "diff": float(R1 - R2), "sdiff": sd,
                                         "sig": float((R1 - R2) / sd), "flag": bool(abs((R1 - R2) / sd) > 2)}
            say(f"{smp}|{bc}|{lab}: R {R1:+.2f} vs {R2:+.2f}, diff {(R1 - R2) / sd:+.1f} sigma")

# --------------------------- A13: where the residual power lives ------------------------
A13 = {}
base = OUT.get("DR4|40|baseline")
if base is not None and not FAST:
    C, k, lam, X = base["C"], base["k"], base["lam"], base["X"]
    fsky = k.mean()

    def cl_of(Cm, lm):
        dl = np.zeros(NPIX)
        dl[k] = Cm[k] / lm[k] - 1.0
        return hp.anafast(dl, lmax=10) / fsky, dl

    cl_dat, dl_dat = cl_of(C, lam)
    rng = np.random.default_rng(71)

    def null_job(seed):
        rg = np.random.default_rng(seed)
        Cp = np.zeros(NPIX)
        Cp[k] = rg.poisson(lam[k])
        rp = fit_multi(Cp, k, X)
        return cl_of(Cp, rp["lam"])

    with mp.get_context("fork").Pool(NPROC) as pool:
        NULL = pool.map(null_job, list(range(1000, 1060)))
    cl_null = np.array([c for c, _ in NULL])
    A13["cl"] = {int(l): {"data": float(cl_dat[l]), "null_mean": float(cl_null[:, l].mean()),
                          "null_sd": float(cl_null[:, l].std()),
                          "excess_sig": float((cl_dat[l] - cl_null[:, l].mean()) / cl_null[:, l].std())} for l in range(1, 11)}

    def to16(m):
        mm = np.where(k, m, hp.UNSEEN)
        return hp.ud_grade(mm, 16, order_in="RING", order_out="RING")

    r16 = to16(dl_dat)
    nulls16 = [to16(dl) for _, dl in NULL]
    gal16 = hp.reorder(np.load(os.path.join(HERE, "..", "week5", "data", "galaxy_counts_nside16_nest.npy")), n2r=True)
    tracers = {"galaxy tracer (Gaia DR4, p>0.9)": np.where(gal16 > 0, np.log10(np.maximum(gal16, 1)), np.nan),
               "abs ecliptic latitude": hp.ud_grade(np.abs(ECL_LAT), 16)}
    for nm in ["dust", "stars", "scan_transits", "scan_nobs", "scan_vpu", "m10", "unwise", "unwisescan", "mcs"]:
        v = template_values(TPL, nm, "lin" if nm == "m10" else "log")
        tracers[f"template {nm}"] = hp.ud_grade(np.where(np.isfinite(v), v, hp.UNSEEN), 16)
    A13["corr"] = {}
    for nm, tr in tracers.items():
        ok = (r16 != hp.UNSEEN) & np.isfinite(tr) & (tr != hp.UNSEEN)
        rr = float(np.corrcoef(r16[ok], tr[ok])[0, 1])
        nl = np.array([np.corrcoef(n[ok], tr[ok])[0, 1] for n in nulls16])
        A13["corr"][nm] = {"r": rr, "null_sd": float(nl.std()), "sig": float((rr - nl.mean()) / nl.std())}
    np.save(os.path.join(HERE, "data", "dr4clean_residual_nside16.npy"), r16)
    say("A13 done")

# ------------------------------------ write-up -----------------------------------------
os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
L = ["# Week 7A: error battery", "",
     f"Pre-registered in PREREG_week7.md (tag prereg-week7). L4 cleaning; errors jackknife x {KAPPA:.2f}. "
     "D in 10^-3; R = component along CMB / D_kin. A variant is flagged if its difference to the baseline has "
     "chi2 (3 dof) > 11.3 or a CMB-component shift > 2 sigma (jackknife of the difference on the same regions).", ""]
for smp in ["DR4", "Quaia"]:
    for bc in [40, 30]:
        L += [f"## {smp}, |b| > {bc}", "", "| variant | N | D | (l, b) | angle to CMB | R | diff chi2 | CMB-comp shift | flag |",
              "|---|---|---|---|---|---|---|---|---|"]
        for v in VARS:
            if v["sample"] != smp or (v["bcut"] != bc and not (bc == 40 and v["name"].split("|")[2].startswith("A4"))):
                continue
            r = REC[v["name"]]
            L.append(f"| {v['name'].split('|')[2]} | {r['nsrc']:,} | {1e3 * r['D']:.1f} +- {1e3 * r['sD']:.1f} | "
                     f"{r['l']:.0f}, {r['b']:.0f} | {r['angle_cmb']:.0f} | {r['R']:+.2f} +- {r['sR']:.2f} | "
                     + (f"{r['delta_chi2']:.1f} | {r['delta_par_sig']:+.1f} sigma | {'**FLAG**' if r['flag'] else 'no'} |"
                        if "delta_chi2" in r else "- | - | - |"))
        L.append("")
L += ["## Halves (a kinematic dipole gives equal R)", "", "| test | R first | R second | difference | flag |", "|---|---|---|---|---|"]
for nm, p in PAIRS.items():
    L.append(f"| {nm} | {p['R1']:+.2f} | {p['R2']:+.2f} | {p['sig']:+.1f} sigma | {'**FLAG**' if p['flag'] else 'no'} |")
nflag = sum(r.get("flag", False) for r in REC.values()) + sum(p["flag"] for p in PAIRS.values())
ntest = sum("flag" in r for r in REC.values()) + len(PAIRS)
L += ["", f"**Flagged: {nflag} of {ntest} comparisons.** "
      + ("No known error shifts the dipole at the present precision." if nflag == 0 else
         "Flagged variants are listed above; the largest shift enters the error budget as a systematic."), ""]
if A13:
    L += ["## A13 (diagnostic): residual power in the clean DR4 map, |b| > 40", "",
          "Null = 60 Poisson skies drawn from the fitted model and cleaned the same way (shot noise, mask and "
          "cleaning; no clustering).", "", "| l | data C_l | null mean | excess (null sd) |", "|---|---|---|---|"]
    for l, c in A13["cl"].items():
        L.append(f"| {l} | {c['data']:.2e} | {c['null_mean']:.2e} | {c['excess_sig']:+.1f} |")
    L += ["", "| map | correlation with residual (NSIDE 16) | in null sd |", "|---|---|---|"]
    for nm, c in A13["corr"].items():
        L.append(f"| {nm} | {c['r']:+.3f} | {c['sig']:+.1f} |")
with open(os.path.join(HERE, "results_week7_battery.md"), "w") as f:
    f.write("\n".join(L) + "\n")
json.dump({"variants": REC, "pairs": PAIRS, "A13": A13, "kappa": KAPPA}, open(os.path.join(HERE, "results_week7_battery.json"), "w"), indent=1)

fig, ax = plt.subplots(1, 2, figsize=(13, 7), sharex=True)
for j, smp in enumerate(["DR4", "Quaia"]):
    names = [v["name"] for v in VARS if v["sample"] == smp]
    y = np.arange(len(names))
    ax[j].errorbar([REC[n]["R"] for n in names], y, xerr=[REC[n]["sR"] for n in names], fmt="o", ms=3)
    ax[j].set_yticks(y)
    ax[j].set_yticklabels([n.split("|", 1)[1] for n in names], fontsize=6)
    ax[j].axvline(1, color="k", lw=0.8, label="motion only")
    ax[j].axvline(2, color="C3", lw=0.8, ls="--", label="2x (CatWISE-like)")
    ax[j].set_xlabel("R = CMB component / D_kin")
    ax[j].set_title(smp)
    ax[j].invert_yaxis()
ax[0].legend(fontsize=7)
plt.tight_layout()
plt.savefig(os.path.join(HERE, "fig_week7_battery.png"), dpi=130)
say("Wrote results_week7_battery.md/.json, fig_week7_battery.png")
