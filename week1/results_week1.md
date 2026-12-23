# Week 1 quick look

Poisson errors only (true errors are larger). No dust/star templates yet.

## Quaia G < 20.0 (Gaia DR3)

Count slope x = 1.41. Expected kinematic D for alpha = 0.5 / 1.0 / 1.5: 5.1 / 5.9 / 6.8 x 10^-3 (Mittal+2024 computed 8.0 x 10^-3 with measured alpha).

| mask | selection fn | cells | quasars | D x 10^3 | l | b | angle to CMB |
|---|---|---|---|---|---|---|---|
| 10 | no | 40298 | 737,501 | 70.5 +- 2.0 | 230 | 34 | 29 deg |
| 10 | yes | 40114 | 737,498 | 26.6 +- 2.3 | 339 | 25 | 62 deg |
| 20 | no | 32106 | 655,346 | 52.6 +- 2.2 | 224 | 41 | 29 deg |
| 20 | yes | 32105 | 655,346 | 21.2 +- 2.4 | 334 | 27 | 57 deg |
| 30 | no | 24209 | 523,087 | 42.0 +- 2.6 | 264 | 42 | 6 deg |
| 30 | yes | 24209 | 523,087 | 14.5 +- 2.9 | 317 | 31 | 43 deg |
| 40 | no | 17528 | 394,292 | 39.4 +- 3.6 | 249 | 30 | 21 deg |
| 40 | yes | 17528 | 394,292 | 8.4 +- 2.4 | 285 | 66 | 21 deg |

Gate G1 preview (|b|>40, no templates yet) vs Mittal+2024 11 (+6/-5) x 10^-3: without selection fn D = 39.4 (OUTSIDE); with selection fn D = 8.4 (inside).

### Code check: fake skies with a hidden dipole

200 Poisson skies on the Quaia |b|>40 footprint, D = 8 x 10^-3 toward the CMB. Recovered component along the CMB: bias -0.01 sigma, pull width 1.09 (should be ~1), 68% coverage 0.64 (should be ~0.68). Mean recovered amplitude 9.5 x 10^-3 (amplitudes are biased high at low signal-to-noise; components are not).

## Gaia DR4 quasar candidates, G < 20.0 (DIRECTION BLINDED)

192 of 192 sky chunks loaded. Directions are rotated by a secret random rotation, so they can be compared with each other but not with the CMB. 'All candidates' includes many stars; purification is week 4.

| sample | mask | cells | sources | D x 10^3 | blinded l | blinded b |
|---|---|---|---|---|---|---|
| all candidates | 10 | 40298 | 1,221,385 | 172.4 +- 1.6 | 192 | 53 |
| all candidates | 20 | 32106 | 968,259 | 112.5 +- 1.5 | 267 | 70 |
| all candidates | 30 | 24209 | 738,350 | 138.6 +- 2.0 | 222 | 58 |
| all candidates | 40 | 17528 | 548,506 | 151.7 +- 2.7 | 208 | 55 |
| gaia_crf_source = true | 10 | 40298 | 860,116 | 64.5 +- 1.8 | 30 | 46 |
| gaia_crf_source = true | 20 | 32106 | 747,604 | 53.6 +- 1.9 | 9 | 45 |
| gaia_crf_source = true | 30 | 24209 | 592,164 | 41.8 +- 1.8 | 349 | 73 |
| gaia_crf_source = true | 40 | 17528 | 445,153 | 37.8 +- 2.1 | 351 | 61 |
