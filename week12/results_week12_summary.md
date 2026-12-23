# Week 12 summary

Pre-registration PREREG_week12.md, commit 98ca79e, tag prereg-week12 (23:54:23 IST, 23 Dec 2026). Numbers in 1e-3.

| Test | Result | Pre-registered verdict |
|---|---|---|
| A: mock skies, 100 per survey | kappa: NVSS 1.11, RACS-low 0.94, LoTSS-DR2 0.96, CatWISE 0.98, Gaia 1.11, RACS-high 1.13; 68% coverage 0.66-0.72 | jackknife errors are close to right; Gaia's 1.70 (week 5) was conservative |
| B: RACS-mid cause | 25-arcsec fixed-resolution RACS-mid minus NVSS on the same sky: +4.3 +- 3.1; native resolution +14.3 +- 3.7; merging at 45 arcsec +13.6 +- 3.7. Post hoc control on identical Dec < 30 cells: native +21.5 +- 4.3, 25-arcsec +4.2 +- 3.1 | **resolution explains it** (the native, declination-dependent resolution of the primary catalogue) |
| C: same-sky differences | NVSS - RACS-low -8.9 +- 4.7 (3-vector p = 3e-4); NVSS - RACS-high +3.4 +- 5.2 (p = 2.5e-4); RACS-low - RACS-high +9.6 +- 6.7 (p = 6e-4); LoTSS pairs unconstrained; CatWISE - Gaia -1.7 +- 4.0 (p = 0.0036) | survey-specific count dipoles: sigma_radio = 13.9 (MLE), 22.2 (84th pct); sigma_IR = 8.1 (MLE), 21.2 (84th pct) per component |
| D: final joint fit, primary set, kappa + measured nuisance | r = 0 p = 0.80; dv = 0 p = 0.85; K-scaled speed 998 +- 725 km/s (+1.0 sigma vs aberration); R2a vs R2b delta chi2 -0.2 | **excess level: none**; R2a vs R2b not distinguished |
| D, kappa only (no nuisance) | primary r = 0 p = 0.002 (3.1 sigma); with RACS-high p = 1e-6 (4.9 sigma), but chi2 of the no-excess model 62 for 18 dof: the surveys disagree with each other | not the pre-registered model |
| Week-11 C2 rerun (DESI response, bug fixed) | delta chi2 (Sb - Sa) = -0.98, same as SDSS | unchanged |

## Reading

Independent surveys of the same sky disagree in their count dipoles by about 1.4e-2 per component (maximum
likelihood), which is as large as the claimed excess. With that measured scatter folded in, the combined dipole shows
no excess over our motion (p = 0.8). The data are consistent with isotropy plus our motion; they cannot test lopsided
matter at the 1e-2 level until survey-to-survey systematics are below it. RACS-mid's outsized dipole comes from its
variable native resolution.
