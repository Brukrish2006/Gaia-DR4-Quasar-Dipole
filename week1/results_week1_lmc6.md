# Week 1 quick look

Poisson errors only (true errors are larger). No dust/star templates yet.

## Quaia G < 20.0 (Gaia DR3)

Count slope x = 1.41. Expected kinematic D for alpha = 0.5 / 1.0 / 1.5: 5.1 / 5.9 / 6.8 x 10^-3 (Mittal+2024 computed 8.0 x 10^-3 with measured alpha).

| mask | selection fn | cells | quasars | D x 10^3 | l | b | angle to CMB |
|---|---|---|---|---|---|---|---|
| 10 | no | 40535 | 742,358 | 71.1 +- 2.0 | 231 | 33 | 29 deg |
| 10 | yes | 40351 | 742,355 | 26.7 +- 2.3 | 339 | 24 | 62 deg |
| 20 | no | 32343 | 660,203 | 52.7 +- 2.2 | 224 | 41 | 29 deg |
| 20 | yes | 32342 | 660,203 | 21.3 +- 2.4 | 333 | 27 | 56 deg |
| 30 | no | 24431 | 527,652 | 41.0 +- 2.5 | 262 | 44 | 4 deg |
| 30 | yes | 24431 | 527,652 | 14.7 +- 2.9 | 316 | 31 | 43 deg |
| 40 | no | 17631 | 396,464 | 38.1 +- 3.5 | 248 | 32 | 21 deg |
| 40 | yes | 17631 | 396,464 | 8.3 +- 2.4 | 286 | 67 | 22 deg |

Gate G1 preview (|b|>40, no templates yet) vs Mittal+2024 11 (+6/-5) x 10^-3: without selection fn D = 38.1 (OUTSIDE); with selection fn D = 8.3 (inside).

### Code check: fake skies with a hidden dipole

200 Poisson skies on the Quaia |b|>40 footprint, D = 8 x 10^-3 toward the CMB. Recovered component along the CMB: bias +0.03 sigma, pull width 0.97 (should be ~1), 68% coverage 0.69 (should be ~0.68). Mean recovered amplitude 9.7 x 10^-3 (amplitudes are biased high at low signal-to-noise; components are not).

## Gaia DR4 quasar candidates, G < 20.0 (DIRECTION BLINDED)

192 of 192 sky chunks loaded. Directions are rotated by a secret random rotation, so they can be compared with each other but not with the CMB. 'All candidates' includes many stars; purification is week 4.

| sample | mask | cells | sources | D x 10^3 | blinded l | blinded b |
|---|---|---|---|---|---|---|
| all candidates | 10 | 40535 | 1,225,624 | 172.0 +- 1.6 | 196 | 53 |
| all candidates | 20 | 32343 | 972,498 | 115.0 +- 1.5 | 273 | 66 |
| all candidates | 30 | 24431 | 742,080 | 139.2 +- 1.9 | 232 | 55 |
| all candidates | 40 | 17631 | 549,507 | 149.3 +- 2.6 | 219 | 53 |
| gaia_crf_source = true | 10 | 40535 | 863,170 | 64.7 +- 1.8 | 21 | 46 |
| gaia_crf_source = true | 20 | 32343 | 750,658 | 56.0 +- 1.9 | 355 | 41 |
| gaia_crf_source = true | 30 | 24431 | 594,898 | 44.6 +- 1.7 | 317 | 55 |
| gaia_crf_source = true | 40 | 17631 | 445,962 | 42.5 +- 2.2 | 322 | 41 |
