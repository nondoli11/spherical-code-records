# spherical-code-records

36 spherical codes in dimensions `d = 6` and `d = 9..19` (`69 <= N <= 238`) improving on listed numerical entries in Henry Cohn's MIT Table of Spherical Codes (`https://spherical-codes.org/`), checked live against `https://spherical-codes.org/plain` at `2026-12-08T05:02:54Z`.

Every code in this repository improves a listed non-polynomial, non-starred entry by at least `0.000013186172` (`1.3186e-05` at `(14, 93)`, up to `-0.006231030820` at `(18, 123)`), sits strictly below its live derived upper bound and upper neighbor `N + 1`, is strictly monotone within every dimension, and passes an uncapped multi-radius tangent-space convergence gate (predicted and actual nonlinear cosine decrease `<= 3.77e-14` across trust radii `1e-8` to `1e-5`, zero rigid-core Maxwell contact deficits, and 60-digit weak-duality KKT stationarity slope `<= 4.44e-08`).

Three codes also strictly improve the listed `N - 1` entry as of `2026-12-08T05:02:54Z`: `(11, 188)` improves `(11, 187)`, `(12, 228)` improves `(12, 227)`, `(18, 123)` improves `(18, 122)`.

## Definition and file format

A spherical code of size `N` in `R^d` is a set of `N` unit vectors `x_1, ..., x_N in S^(d-1)` (`||x_i||_2 = 1`). Its quality is measured by the maximum pairwise inner product (cosine of the minimal angular separation):

```
M(X) = max_{1 <= i < j <= N} <x_i, x_j> / (||x_i||_2 ||x_j||_2)
```

Smaller `M(X)` corresponds to a larger minimal angle between distinct points. Following `spherical-codes.org`, reported 12-decimal values `ceil12(M)` are rigorous upper bounds obtained by rounding `M(X)` upward (`ROUND_CEILING`) to 12 decimal places.

Each file `codes/sc_<d>_<N>.txt` follows the plain-text input specification of `https://spherical-codes.org/upload-code`:

- Pure ASCII with Unix LF line endings (no carriage returns, no tabs).
- Exactly `N` lines, one point per line, with `d` comma-separated decimal coordinates printed to 20 or 22 decimal places (re-normalized in 100-digit arithmetic before export).
- Raw 100-digit spherical normalization error `max_i | ||x_i||_2 - 1 | <= 9.68e-21` across all 36 files (`<= 1e-18` gate), and post-IEEE-754 float64 round-trip normalization error `<= 8.85e-17` (`<= 1e-14` gate).
- Exact agreement `ceil12(M_raw) == ceil12(M_fp64)` across all 36 codes (verified also under three standard float64 re-normalization formulas), so double-precision storage on `spherical-codes.org` reproduces the same 12-decimal upper bound.

## Method, provenance, and local optimality checks

Candidate point sets were found using smooth minimax continuation (`p`-norm and log-sum-exp annealing on `S^(d-1)`) from multi-start initializations combining independent random starts and warm-start perturbations of existing table entries (defect teleportation, pruning from larger `N`, and hole insertion from smaller `N`), followed by active-set sequential quadratic programming and 80-bit extended-precision tangent-space minimax sequential linear programming (SLP) with second-order curvature correction (Fletcher SOC), then re-normalized in 100-digit arithmetic before export.

All 36 codes represent distinct local optima strictly below the prior table entries (not re-polishes of incumbents). In particular, for `(14, 140)` (prior entry by A. Canli, 2026), the search pool included defect-perturbed warm starts derived from the prior entry alongside random starts; the resulting configuration is a distinct, strictly tighter local optimum (`0.269098370210` vs. `0.269114186344`).

Because `spherical-codes.org` requires numerical submissions to be optimized to at least 12 digits, every included code passed all four uncapped local-optimality checks (codes that did not stall cleanly below `1e-13` were excluded):

1. **Uncapped multi-radius SLP + SOC sweep (`sweep_pred_1e5 < 1e-13`):** tangent-space minimax LP solved across four trust-region radii `Delta in {1e-8, 1e-7, 1e-6, 1e-5}` (no step-size cap hiding nonzero slope) together with exact 80-bit nonlinear step evaluation and Fletcher SOC. Across all 36 codes, the worst predicted decrease at any radius up to `1e-5` is `<= 3.77e-14` (exact worst `3.7682e-14`), and the worst actual nonlinear decrease is `<= 3.77e-14` (exact worst `3.7681e-14`).
2. **Exact 60-digit weak-duality KKT stationarity slope (`dual_slope_L1`):** from nonnegative active-pair dual multipliers (`sum lambda_p = 1`), the tangent-projected stationarity residual `R = sum_i || P_i (sum_j lambda_ij x_j) ||_1` is evaluated in 60-digit exact arithmetic from the exported coordinates. Across all 36 codes, `dual_slope_L1 <= 4.44e-08` (exact worst `4.4352e-08`; 33 of 36 are `<= 1e-12` and 34 of 36 are `<= 1e-9`).
3. **Rigid-core Maxwell contact count (`rigid_core_excess >= 0`):** after iteratively pruning rattlers (points with fewer than `d` contacts within `1e-10` of `M`), every code's rigid core has at least the Maxwell isostatic contact count `N_core * (d - 1) - d * (d - 1) / 2 + 1` (zero contact deficits across all 36 codes).
4. **Exact 100-digit top-pair contact gap (`gap2_exact`):** the exact difference between the largest and second-largest pairwise cosines evaluated at 100-digit precision is positive for all 36 files and at most `1.98e-15` (exact worst `1.9701e-15`).

Full 30-decimal cosines, raw normalization errors, active contact counts within `1e-12` (`contacts_1e12`), `gap2_exact`, `sweep_pred_1e5`, `dual_slope_L1`, `rigid_core_excess`, and prior table attributions are recorded in [`RESULTS.csv`](RESULTS.csv).

## Notable entries

- `(18, 123)`: `0.187727731863 -> 0.181496701043` (`delta = -0.006231030820`, prior entry by Vadim Borisov, 2026); `1,939` active contacts within `1e-12`, matching the exact Maxwell rigidity count `N*(d - 1) - d*(d - 1)/2 + 1 = 123*17 - 153 + 1 = 1,939`, with `sweep_pred_1e5 = 5.390e-16`.
- `(11, 229)`: `0.422533921443 -> 0.418626877823` (`delta = -0.003907043620`, prior entry by Antoine Jay, 2026); `2,587` contacts, `sweep_pred_1e5 = 2.011e-16`.
- `(12, 184)`: `0.348469555767 -> 0.346245799443` (`delta = -0.002223756324`, prior entry by Antoine Jay, 2026); `1,882` contacts, `sweep_pred_1e5 = 1.709e-16`.
- `(11, 188)`: `0.394969061342 -> 0.393274152487` (`delta = -0.001694908855`, prior entry by Antoine Jay, 2026); `1,954` contacts, `sweep_pred_1e5 = 1.777e-16`; also improves `(11, 187)`.
- `(18, 227)`: `0.236123077597 -> 0.234956403374` (`delta = -0.001166674223`, prior entry by Vadim Borisov, 2026); `6,952` contacts, `sweep_pred_1e5 = 1.419e-16`.
- `(12, 211)`: `0.376029253032 -> 0.375000000001` (`delta = -0.001029253031`, prior entry by Antoine Jay, 2026); converges to exactly `3/8` (`0.375` to more than 16 decimal digits; exact cosine `0.375000000000000000100709000253`, minimal polynomial `8x - 3`, `ceil12 = 0.375000000001` in double-precision storage), with `4,899` contacts at `3/8` (`193`-point rigid core, `18` rattlers, `sweep_pred_1e5 = 2.036e-19`, `dual_slope_L1 = 4.591e-16`). This code is distinct from the Ericson-Zinoviev `(12, 210)` code plus one point (the Ericson-Zinoviev code has 8 distinct inner products, whereas our 211-point code has a completely different inner-product spectrum).
- `(12, 228)`: `0.386249042680 -> 0.385608386616` (`delta = -0.000640656064`, prior entry by A. Canli, 2026); `2388` contacts, `rigid_core_excess = 0`, `sweep_pred_1e5 = 1.733e-19`; also improves `(12, 227)`.

## Verification

[`verify.py`](verify.py) uses only the Python 3 standard library (`decimal` at 100-digit precision, zero external dependencies). For each code file, it checks file formatting, exact point count and dimension, 100-digit raw and IEEE-754 float64 round-trip unit-norm errors, exact 100-digit maximum pairwise cosines `M_raw` and `M_fp64`, `ceil12(M_raw) == ceil12(M_fp64)`, exact consistency with [`RESULTS.csv`](RESULTS.csv), and strict monotonicity across every dimension.

Verify all 36 codes (takes about 7 seconds):

```sh
python3 verify.py codes/
```

Verify a single code file:

```sh
python3 verify.py codes/sc_18_123.txt
```

Run the built-in positive and negative self-tests (perturbed tightest contact pair, non-unit vector, wrong point count, non-finite tokens, wrong dimension, and CRLF rejection):

```sh
python3 verify.py --selftest codes/
```

Verify file checksums:

```sh
sha256sum -c SHA256SUMS
```

## Breakdown by dimension

| Dimension `d` | Codes | Largest cosine drop | `N` values |
|---:|---:|---:|---|
| 6 | 1 | `-0.000021373638` (`N = 145`) | 145 |
| 9 | 1 | `-0.000069106797` (`N = 71`) | 71 |
| 10 | 5 | `-0.000591798719` (`N = 195`) | 93, 158, 168, 195, 198 |
| 11 | 9 | `-0.003907043620` (`N = 229`) | 127, 168, 173, 180, 188, 197, 201, 226, 229 |
| 12 | 5 | `-0.002223756324` (`N = 184`) | 92, 96, 184, 211, 228 |
| 13 | 3 | `-0.000389804872` (`N = 148`) | 94, 130, 148 |
| 14 | 4 | `-0.000123783327` (`N = 238`) | 93, 140, 155, 238 |
| 15 | 1 | `-0.000767100160` (`N = 171`) | 171 |
| 16 | 2 | `-0.000546994958` (`N = 182`) | 175, 182 |
| 17 | 2 | `-0.000091976169` (`N = 69`) | 69, 103 |
| 18 | 2 | `-0.006231030820` (`N = 123`) | 123, 227 |
| 19 | 1 | `-0.000134697351` (`N = 208`) | 208 |

## Prior attribution summary

Across the 36 improved entries as read from `spherical-codes.org` at `2026-12-08T05:02:54Z`:

- Antoine Jay (2026): 15 entries
- Vadim Borisov (2026): 14 entries
- A. Canli (2026), *Certified local optimality of spherical codes: a census of Cohn's table* (preprint, 2026): 4 entries
- Henry Cohn (2026): 2 entries
- Ilmari Vahteristo (2026), *New spherical codes by tuning an annealing solver* (preprint, 2026, `arXiv:2610.19988`): 1 entry

## Complete table of 36 codes (checked `2026-12-08T05:02:54Z`)

| # | `(d, N)` | Live cosine (2026-12-08) | New `ceil12` | Improvement (`delta`) | Contacts (`<= 1e-12`) | `gap2_exact` | Sweep pred (`<= 1e-5`) | Dual slope `R` | Rigid excess | Prior entry | File |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| 1 | `(6, 145)` | `0.639669634148` | `0.639648260510` | `-0.000021373638` | 704 | `1.019e-16` | `9.669e-16` | `1.525e-14` | `0` | Vadim Borisov (2026) | [`sc_6_145.txt`](codes/sc_6_145.txt) |
| 2 | `(9, 71)` | `0.328557229113` | `0.328488122316` | `-0.000069106797` | 533 | `4.821e-17` | `1.920e-16` | `3.160e-14` | `0` | Ilmari Vahteristo (2026) | [`sc_9_71.txt`](codes/sc_9_71.txt) |
| 3 | `(10, 93)` | `0.328295619401` | `0.328115834710` | `-0.000179784691` | 784 | `1.323e-17` | `1.312e-16` | `1.517e-14` | `0` | Henry Cohn (2026) | [`sc_10_93.txt`](codes/sc_10_93.txt) |
| 4 | `(10, 158)` | `0.404274242353` | `0.403816405560` | `-0.000457836793` | 1719 | `1.428e-18` | `1.688e-16` | `2.182e-14` | `+341` | Vadim Borisov (2026) | [`sc_10_158.txt`](codes/sc_10_158.txt) |
| 5 | `(10, 168)` | `0.410180419763` | `0.410127582442` | `-0.000052837321` | 1547 | `1.727e-20` | `1.343e-19` | `1.112e-14` | `+88` | Antoine Jay (2026) | [`sc_10_168.txt`](codes/sc_10_168.txt) |
| 6 | `(10, 195)` | `0.437369750893` | `0.436777952174` | `-0.000591798719` | 2087 | `6.764e-18` | `2.295e-16` | `3.249e-16` | `+394` | Antoine Jay (2026) | [`sc_10_195.txt`](codes/sc_10_195.txt) |
| 7 | `(10, 198)` | `0.439879503290` | `0.439584822997` | `-0.000294680293` | 1666 | `4.071e-17` | `2.449e-16` | `3.540e-16` | `0` | Vadim Borisov (2026) | [`sc_10_198.txt`](codes/sc_10_198.txt) |
| 8 | `(11, 127)` | `0.331404418900` | `0.331300095583` | `-0.000104323317` | 1216 | `3.646e-17` | `2.135e-16` | `8.293e-14` | `0` | Antoine Jay (2026) | [`sc_11_127.txt`](codes/sc_11_127.txt) |
| 9 | `(11, 168)` | `0.380322659812` | `0.378934565635` | `-0.001388094177` | 1606 | `1.923e-17` | `1.474e-16` | `1.036e-13` | `0` | Antoine Jay (2026) | [`sc_11_168.txt`](codes/sc_11_168.txt) |
| 10 | `(11, 173)` | `0.383373354640` | `0.382695239955` | `-0.000678114685` | 1666 | `3.119e-17` | `2.207e-16` | `2.389e-13` | `0` | Antoine Jay (2026) | [`sc_11_173.txt`](codes/sc_11_173.txt) |
| 11 | `(11, 180)` | `0.387910863816` | `0.387300955222` | `-0.000609908594` | 1726 | `7.686e-18` | `1.477e-16` | `1.834e-14` | `0` | Antoine Jay (2026) | [`sc_11_180.txt`](codes/sc_11_180.txt) |
| 12 | `(11, 188)` | `0.394969061342` | `0.393274152487` | `-0.001694908855` | 1954 | `1.167e-17` | `1.777e-16` | `4.266e-16` | `+188` | Antoine Jay (2026) | [`sc_11_188.txt`](codes/sc_11_188.txt) |
| 13 | `(11, 197)` | `0.397049844510` | `0.396956586050` | `-0.000093258460` | 2090 | `1.641e-17` | `1.925e-16` | `1.395e-13` | `+184` | Vadim Borisov (2026) | [`sc_11_197.txt`](codes/sc_11_197.txt) |
| 14 | `(11, 201)` | `0.398535348923` | `0.397775349828` | `-0.000759999095` | 2394 | `1.238e-18` | `2.038e-16` | `1.717e-13` | `+648` | Vadim Borisov (2026) | [`sc_11_201.txt`](codes/sc_11_201.txt) |
| 15 | `(11, 226)` | `0.418018729031` | `0.416963353008` | `-0.001055376023` | 2223 | `1.719e-17` | `2.036e-16` | `2.102e-08` | `+18` | Antoine Jay (2026) | [`sc_11_226.txt`](codes/sc_11_226.txt) |
| 16 | `(11, 229)` | `0.422533921443` | `0.418626877823` | `-0.003907043620` | 2587 | `1.771e-17` | `2.011e-16` | `8.065e-14` | `+351` | Antoine Jay (2026) | [`sc_11_229.txt`](codes/sc_11_229.txt) |
| 17 | `(12, 92)` | `0.257807677645` | `0.257730716946` | `-0.000076960699` | 837 | `3.769e-17` | `1.967e-16` | `1.744e-13` | `0` | Henry Cohn (2026) | [`sc_12_92.txt`](codes/sc_12_92.txt) |
| 18 | `(12, 96)` | `0.259737481703` | `0.259592003085` | `-0.000145478618` | 870 | `3.687e-18` | `1.282e-16` | `6.724e-14` | `0` | Vadim Borisov (2026) | [`sc_12_96.txt`](codes/sc_12_96.txt) |
| 19 | `(12, 184)` | `0.348469555767` | `0.346245799443` | `-0.002223756324` | 1882 | `8.450e-18` | `1.709e-16` | `4.454e-16` | `0` | Antoine Jay (2026) | [`sc_12_184.txt`](codes/sc_12_184.txt) |
| 20 | `(12, 211)` | `0.376029253032` | `0.375000000001` | `-0.001029253031` | 4899 | `6.651e-21` | `2.036e-19` | `4.591e-16` | `+2841` | Antoine Jay (2026) | [`sc_12_211.txt`](codes/sc_12_211.txt) |
| 21 | `(12, 228)` | `0.386249042680` | `0.385608386616` | `-0.000640656064` | 2388 | `6.422e-21` | `1.733e-19` | `3.003e-14` | `0` | A. Canli (2026) | [`sc_12_228.txt`](codes/sc_12_228.txt) |
| 22 | `(13, 94)` | `0.244019321891` | `0.243892652565` | `-0.000126669326` | 1015 | `2.926e-17` | `1.630e-16` | `7.973e-15` | `0` | Vadim Borisov (2026) | [`sc_13_94.txt`](codes/sc_13_94.txt) |
| 23 | `(13, 130)` | `0.284578933880` | `0.284484933869` | `-0.000094000011` | 1471 | `3.220e-17` | `1.573e-16` | `1.116e-13` | `0` | A. Canli (2026) | [`sc_13_130.txt`](codes/sc_13_130.txt) |
| 24 | `(13, 148)` | `0.295975358348` | `0.295585553476` | `-0.000389804872` | 1555 | `9.687e-19` | `1.595e-16` | `7.316e-16` | `0` | Vadim Borisov (2026) | [`sc_13_148.txt`](codes/sc_13_148.txt) |
| 25 | `(14, 93)` | `0.211603999313` | `0.211590813141` | `-0.000013186172` | 1118 | `3.153e-17` | `1.692e-16` | `9.663e-13` | `0` | Antoine Jay (2026) | [`sc_14_93.txt`](codes/sc_14_93.txt) |
| 26 | `(14, 140)` | `0.269114186344` | `0.269098370210` | `-0.000015816134` | 1690 | `2.060e-17` | `1.755e-16` | `2.554e-14` | `0` | A. Canli (2026) | [`sc_14_140.txt`](codes/sc_14_140.txt) |
| 27 | `(14, 155)` | `0.275736039696` | `0.275626440717` | `-0.000109598979` | 1886 | `2.279e-17` | `2.026e-16` | `1.386e-13` | `0` | Antoine Jay (2026) | [`sc_14_155.txt`](codes/sc_14_155.txt) |
| 28 | `(14, 238)` | `0.331580263429` | `0.331456480102` | `-0.000123783327` | 2718 | `4.525e-18` | `1.886e-16` | `1.490e-14` | `+39` | Vadim Borisov (2026) | [`sc_14_238.txt`](codes/sc_14_238.txt) |
| 29 | `(15, 171)` | `0.257077687883` | `0.256310587723` | `-0.000767100160` | 1814 | `1.904e-16` | `1.689e-15` | `2.222e-14` | `0` | Vadim Borisov (2026) | [`sc_15_171.txt`](codes/sc_15_171.txt) |
| 30 | `(16, 175)` | `0.242225294068` | `0.241884546136` | `-0.000340747932` | 6161 | `1.970e-15` | `3.768e-14` | `6.484e-16` | `+3790` | Vadim Borisov (2026) | [`sc_16_175.txt`](codes/sc_16_175.txt) |
| 31 | `(16, 182)` | `0.246001048787` | `0.245454053829` | `-0.000546994958` | 5272 | `1.801e-15` | `1.109e-14` | `4.402e-16` | `+2796` | Antoine Jay (2026) | [`sc_16_182.txt`](codes/sc_16_182.txt) |
| 32 | `(17, 69)` | `0.127047582896` | `0.126955606727` | `-0.000091976169` | 905 | `8.058e-20` | `9.173e-17` | `2.251e-13` | `0` | Antoine Jay (2026) | [`sc_17_69.txt`](codes/sc_17_69.txt) |
| 33 | `(17, 103)` | `0.170712532762` | `0.170674053422` | `-0.000038479340` | 1921 | `1.612e-17` | `1.469e-16` | `1.879e-10` | `+584` | A. Canli (2026) | [`sc_17_103.txt`](codes/sc_17_103.txt) |
| 34 | `(18, 123)` | `0.187727731863` | `0.181496701043` | `-0.006231030820` | 1939 | `7.914e-18` | `5.390e-16` | `2.597e-13` | `0` | Vadim Borisov (2026) | [`sc_18_123.txt`](codes/sc_18_123.txt) |
| 35 | `(18, 227)` | `0.236123077597` | `0.234956403374` | `-0.001166674223` | 6952 | `1.670e-18` | `1.419e-16` | `6.600e-16` | `+3789` | Vadim Borisov (2026) | [`sc_18_227.txt`](codes/sc_18_227.txt) |
| 36 | `(19, 208)` | `0.213150215670` | `0.213015518319` | `-0.000134697351` | 5448 | `6.411e-19` | `1.306e-14` | `4.435e-08` | `+1874` | Vadim Borisov (2026) | [`sc_19_208.txt`](codes/sc_19_208.txt) |

## License

MIT License. See [`LICENSE`](LICENSE).
