# Week 9 A and B: radio positional test; local-structure test on RACS-mid1 and LoTSS-DR2

Pre-registered in PREREG_week9.md (tag prereg-week9). NSIDE 16, |b| > 30, jackknife over NSIDE-4 regions. D in 10^-3; R = CMB component / D_kin.

## A. Positional test (radio sources on Gaia DR4 galaxy candidates, p > 0.5)

| survey | radius | sources | matched | chance | net share | CMB comp before | after removal | shift (sigma) | matched group: D, (l, b), angle to CMB | verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| NVSS | 10" | 420,408 | 7,003 | 321 | 1.59% | 10.4 +- 4.4 | 7.8 | -0.60 | 109 +- 35, (292, 50), 18 deg | does not matter |
| RACS-low | 5" | 467,133 | 6,422 | 117 | 1.35% | 17.9 +- 6.0 | 15.5 | -0.40 | 142 +- 53, (273, 29), 20 deg | does not matter |
| RACS-mid1 | 5" | 457,489 | 6,323 | 94 | 1.36% | 27.1 +- 6.1 | 25.1 | -0.31 | 110 +- 40, (258, 45), 5 deg | does not matter |
| LoTSS-DR2 | 3" | 496,207 | 14,002 | 54 | 2.81% | 13.2 +- 18.5 | 9.7 | -0.19 | 260 +- 135, (319, 3), 65 deg | does not matter |

## B. Local-structure test

| survey | K | C1 r (sd above null) | positive control | raw CMB comp (R) | corrected CMB comp (R) | template | verdict |
|---|---|---|---|---|---|---|---|
| RACS-mid1 | 3.59 | +0.146 (+5.3) | +0.398 | 27.1 +- 6.1 (+6.11) | 24.4 +- 5.8 (+5.52) | +4.4 sigma | REPLICATED |

Injection (RACS-mid1): f = 0.01: +0.156 (+5.7 sd), f = 0.02: +0.166 (+6.1 sd), f = 0.05: +0.194 (+7.2 sd), f = 0.1: +0.235 (+8.7 sd)
| LoTSS-DR2 | 3.22 | +0.185 (+2.0) | +0.561 | 13.2 +- 18.5 (+3.32) | 8.0 +- 18.7 (+2.00) | +3.2 sigma | not replicated |

Injection (LoTSS-DR2): f = 0.01: +0.207 (+2.2 sd), f = 0.02: +0.227 (+2.5 sd), f = 0.05: +0.283 (+3.2 sd), f = 0.1: +0.356 (+4.1 sd)
