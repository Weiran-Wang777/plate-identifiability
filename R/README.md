# k80(): plate-number threshold

`k80.R` implements the threshold reported in the paper. It is the packaged form of
`scripts/36_rpm_power_sim.R`, with the simulation refactored into callable
functions and no hard-coded paths or outputs.

## Functions

| function | purpose |
| --- | --- |
| `plate_power(k, tau2, vw, nsim, bgrid, seed)` | one grid cell: identifiability of tau2, type I error of the z and t tests at tau2 = 0, MDE at 80% power |
| `k80(icc, vw, ks, nsim, seed)` | threshold: smallest plate number whose identifiability reaches 0.80, with linear interpolation on the `ks` grid; returns the curve |
| `k80_table(iccs, vw, nsim, seed)` | the three simulated rows of Table 2 |

`vw` defaults to 0.00134, the observed within-plate slope variance of the DENV
data on the per-million-host-transcript scale. `tau2` is derived from ICC as
`vw * icc / (1 - icc)`.

## Usage

```r
source("R/k80.R")

k80_table()                       # ICC 0.50 / 0.65 / 0.87 -> k80 32 / 14 / 5 plates
k80(0.65)                         # one ICC, with the identifiability curve
plate_power(8, tau2 = 0.00253)    # one design
```

## Verification

Defaults as shipped (20 000 replicates per cell, seed 20261122), matching the
values reported in the paper:

| ICC | k80 | ident at k = 3 | 4 | 5 | 8 |
| --- | --- | --- | --- | --- | --- |
| 0.50 | 31.6 | 0.153 | 0.197 | 0.236 | 0.324 |
| 0.6537 | 13.7 | 0.275 | 0.358 | 0.430 | 0.593 |
| 0.8660 | 4.7 | 0.605 | 0.741 | 0.830 | 0.951 |

MDE at the observed designs: 0.0716 (k = 8, ICC 0.65), 0.2117 (k = 4, ICC 0.87),
0.3239 (k = 3, ICC 0.87). Null type I error with t(k-1): 0.042 / 0.039 / 0.024.

At `nsim = 3000` the run takes a few seconds and the same three thresholds come
out as 31.2 / 14.4 / 4.7, that is within one plate; individual cells differ by a
few percentage points.

## Scale invariance

`k80()` is invariant to the absolute scale of `vw`. Because `tau2` is derived from
`vw` and `icc`, multiplying `vw` by any factor leaves the threshold unchanged at a
fixed seed; with the seed set per grid cell, `scripts/40_vw_sensitivity.R` gives
13.5 / 13.5 / 13.5 at ICC 0.65 and 4.8 / 4.8 / 4.8 at 0.87 for 0.5x / 1x / 2x.
Without a per-cell seed a single shared random stream produces movements of a
fraction of a plate, which is simulation noise rather than an effect of `vw`.

## Requirements

R 4.4.1, base packages only (`stats`). No compilation, no dependencies beyond R.
