# Week 7C: CatWISE leakage test

Pre-registered in PREREG_week7.md (tag prereg-week7). Secrest et al. (2021) CatWISE2020 AGN, W1 < 16.4, |b| > 30, their point-source masks; equatorial NSIDE 64 cells fully inside the mask. Poisson fit with a linear ecliptic-latitude term. Errors: jackknife over NSIDE-4 regions (no kappa). D_kin = 7.21e-3 (x = 1.7, mean alpha = 1.26). D in 10^-3.

| fit | N | D | (l, b) | angle to CMB | CMB comp | R |
|---|---|---|---|---|---|---|
| C0 CatWISE, linear ecliptic (Secrest-like) | 1,309,213 | 15.69 +- 2.53 | 239, 28 | 28 | 13.86 +- 2.35 | +1.92 |
| C0b CatWISE, L4 dust+stars + linear ecliptic | 1,309,213 | 15.42 +- 2.68 | 238, 30 | 27 | 13.74 +- 2.43 | +1.91 |
| C2 CatWISE minus DR4 not-in-Quaia matches | 1,294,957 | 16.70 +- 2.61 | 236, 32 | 26 | 14.97 +- 2.50 | +2.08 |
| C2 CatWISE minus DR4 CRF galaxy-candidate matches | 1,305,444 | 15.63 +- 2.53 | 238, 28 | 29 | 13.73 +- 2.36 | +1.90 |
| C2 matched subgroup only (CatWISE & DR4 not-in-Quaia) | 14,256 | 148.86 +- 23.66 | 327, -66 | 124 | -83.81 +- 30.47 | -11.63 |
| C4 CatWISE minus Gaia galaxy candidates p>0.5 | 1,297,706 | 15.11 +- 2.53 | 236, 27 | 30 | 13.08 +- 2.39 | +1.81 |
| C4 matched subgroup only (p>0.5) | 11,507 | 126.19 +- 31.87 | 287, 32 | 24 | 115.48 +- 25.16 | +16.02 |
| C4 CatWISE minus Gaia galaxy candidates p>0.9 | 1,301,838 | 15.34 +- 2.52 | 237, 28 | 30 | 13.35 +- 2.38 | +1.85 |
| C4 matched subgroup only (p>0.9) | 7,375 | 139.48 +- 37.31 | 296, 28 | 32 | 118.61 +- 29.03 | +16.45 |

C0: angle to the Secrest et al. (2021) direction 0.8 deg; reproduction **PASS**.

## C1 correlation with the Gaia DR4 galaxy tracer (NSIDE 16 residual maps)

| sample | r | null mean +- sd (200 rotations about the Galactic pole) | sd above null |
|---|---|---|---|
| CatWISE | +0.004 | -0.001 +- 0.020 | +0.2 |
| DR4 in Quaia (control) | -0.014 | -0.007 +- 0.023 | -0.3 |
| DR4 not in Quaia (positive control) | +0.399 | +0.028 +- 0.038 | +9.8 |
| CatWISE vs DR4 not-in-Quaia residual (exploratory) | +0.007 | -0.001 +- 0.020 | +0.4 |

## C2 overlap with the DR4 galaxy-like group

```
{
 "catwise_n": 1355352,
 "matched_to_DR4_notQuaia": 14859,
 "matched_to_DR4_inQuaia": 381685,
 "matched_to_DR4_CRF_galaxy_candidates": 3899,
 "DR4_notQuaia_n": 82191,
 "DR4_notQuaia_in_CatWISE": 14878,
 "DR4_notQuaia_in_CatWISE_share": 0.1810173863318368
}
```

## C3 SDSS DR16Q superset spectra of CatWISE AGN (SDSS footprint only; descriptive)

```
{
 "catwise_with_sdss_spectrum": 198238,
 "autoclass_counts": {
  "QSO": 137743,
  "UNK": 56402,
  "VI": 2175,
  "GALAXY": 1390,
  "STAR": 528
 },
 "is_qso_final_counts": {
  "1": 195277,
  "0": 2652,
  "-2": 280,
  "2": 29
 },
 "share_GALAXY_or_STAR": 0.009675238854306439,
 "share_z_lt_0p3_among_isq1": 0.01323248513649841,
 "share_not_quasar_isq_le0": 0.014790302565602962,
 "not-in-Quaia matched: n": 2473,
 "not-in-Quaia matched: share z<0.3 or non-quasar": 0.1293974929235746,
 "in-Quaia matched: n": 129441,
 "in-Quaia matched: share z<0.3 or non-quasar": 0.018015930037623317
}
```

## C4 Gaia DR4 galaxy candidates

```
{
 "p>0.5: matched": 11911,
 "p>0.5: share": 0.008788122937805086,
 "p>0.5: median z_ugc of galaxy candidates": 0.10900541799999999,
 "p>0.9: matched": 7627,
 "p>0.9: share": 0.005627320430412174,
 "p>0.9: median z_ugc of galaxy candidates": 0.100502655
}
```

## Sensitivity (exploratory): inject a fraction f of the DR4 galaxy-like group into CatWISE

| f | C1 r | sd above null | CatWISE D | CMB comp |
|---|---|---|---|---|
| 0.005 | +0.015 | +0.8 | 15.61 | 13.93 |
| 0.010 | +0.027 | +1.4 | 15.56 | 14.00 |
| 0.020 | +0.051 | +2.6 | 15.53 | 14.14 |
| 0.050 | +0.116 | +5.8 | 15.94 | 14.55 |
| 0.100 | +0.203 | +10.2 | 17.89 | 15.20 |

## Decision (pre-registered)

**local-galaxy leakage does NOT explain the CatWISE excess**

Shifts of the CMB component after removals (10^-3): C2 CatWISE minus DR4 not-in-Quaia matches: +1.11, C2 CatWISE minus DR4 CRF galaxy-candidate matches: -0.13, C4 CatWISE minus Gaia galaxy candidates p>0.5: -0.78, C4 CatWISE minus Gaia galaxy candidates p>0.9: -0.51
