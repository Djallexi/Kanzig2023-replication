# Replication and Extensions of Känzig, *The Unequal Economic Consequences of Carbon Pricing*

Group project

This repository replicates in R the baseline proxy SVAR of Känzig ([NBER WP 31221](https://doi.org/10.3386/w31221), conditionally accepted at the *American Economic Review*). The target is Figure 3 of the paper: the response of the euro-area economy to a carbon policy shock, identified with high-frequency surprises in EU carbon futures. The replication is the starting point for three extensions, listed below.

## Run it

One file does everything: it checks the data, estimates the model and writes all the results. Apart from installing missing R packages, no internet connection is needed.

```r
# R >= 4.1, from this folder (packages readxl and ggplot2 are installed if missing)
source("replicate_kanzig.R")
```

or, in a terminal opened in this folder:

```bash
Rscript replicate_kanzig.R
```

A full run (10,000 bootstrap draws) takes about a minute. For a quick test, use `KANZIG_NBOOT=500 Rscript replicate_kanzig.R`.

## Method

The method follows the author's replication package ([openICPSR 246171-V1](https://doi.org/10.3886/E246171V1), files `s3a_proxyVAR_baseline.m` and `runProxyVAR.m`). It is re-implemented here in R; the author's code is not redistributed.

| Step | What is done |
|---|---|
| Data | 8 euro-area monthly series, 1999M01–2019M12, from [dkaenzig/carbonpolicyshocks](https://github.com/dkaenzig/carbonpolicyshocks): HICP energy, GHG emissions, HICP, industrial production, two-year rate, unemployment rate, real EUROSTOXX50, real Brent. Log levels ×100, except the two rates. |
| Model | VAR(6) in levels with a constant and a dummy for 2011M07–2012M03, estimated by OLS (QR decomposition, as Matlab's backslash). |
| Instrument | Monthly carbon policy surprise, set to zero before 2005. |
| Identification | 2SLS of the VAR residuals on the HICP energy residual, instrumented by the surprise. The shock raises energy prices by 1% on impact. |
| Bootstrap | Residual-based moving-block bootstrap (Jentsch and Lunsford, 2019): 10,000 draws, block length 20. The surprise is centred over its non-zero values, and draws with fewer than 15 surprises are redrawn. |
| Random numbers | The same as the author's: Matlab's `rng(123)` stream, reproduced in R (see below). |
| Bias correction | Point estimate = 2 × OLS − bootstrap median. |
| Bands | Hall percentile intervals at 68% and 90%: 2 × OLS − bootstrap quantiles, computed with Matlab's quantile rule (R's `type = 5`). |
| Shock series | Stock and Watson (2018), built with the bias-corrected impact vector. |

## Results

![Replication of Figure 3](output/fig3_irf_carbon_policy_shock.png)

| | Replication | Author's code (package output) | Paper text |
|---|---|---|---|
| First stage: robust F-statistic | **16.85** | 16.85 | 16.85 |
| First stage: R² | **2.38%** | 2.38% | 2.38% |
| Correlation with the published shock series | **1.0000** | — | — |
| GHG emissions, trough | −0.75% (month 14) | −0.75% (month 14) | about −0.75% |
| Industrial production, trough | −0.87% (month 15) | −0.87% (month 15) | nearly −1% |
| HICP, peak | +0.17% (month 1) | +0.17% (month 1) | nearly +0.2% |
| Unemployment rate, peak | +0.14 pp (month 25) | +0.14 pp (month 25) | about +0.15 pp |
| Real stock prices, trough | −2.75% (month 5) | −2.75% (month 5) | nearly −3% |

Compared with the responses and bands saved in the author's package (`IRFsbase.mat`), the replication agrees at every horizon and for every variable to within 3 × 10⁻⁵, the largest gap being on the oil-price bands, whose values go up to 13. The shock series differs from the published one by at most 4 × 10⁻⁶. The data and the instrument are identical to the author's down to the last digit, and so are the bootstrap draws. The only differences left are the rounding errors of floating-point arithmetic, which Matlab and R accumulate differently over 10,000 simulations of a VAR in levels.

### Same random numbers as Matlab

The author's code calls `rng(123)` and draws the block starts as `ceil(227 * rand(13, 1))`. Matlab and R both use the Mersenne Twister generator, but they seed it differently and build a uniform draw differently: Matlab takes two 32-bit outputs for each draw, R takes one. The script loads into R the generator state that Matlab's `rng(123)` creates and rebuilds Matlab's draws from R's 32-bit outputs (`matlab_rng()` and `matlab_rand()` in `replicate_kanzig.R`). As a check, `matlab_rng(1); matlab_rand(5)` returns 0.4170, 0.7203, 0.0001, 0.3023, 0.1468, the numbers Matlab's `rng(1); rand(1, 5)` returns.

### A note on the shock series

A first version of this replication built the shock from the OLS impact vector and found a correlation of 0.995 with the published series. [`checks/shock_correlation_check.R`](checks/shock_correlation_check.R) tracked the cause down (results in [`output/check_shock_correlation.txt`](output/check_shock_correlation.txt)):

- The published shock is an exact linear combination of our VAR residuals, with an R² of 1.000000. The data, the lags and the residuals are therefore identical.
- Only the impact vector differed. The author builds the shock with the bias-corrected impact vector (2 × OLS − bootstrap median), not the OLS one. With his choice, the correlation is 1.0000.

## Output files

| File | Content |
|---|---|
| `output/fig3_irf_carbon_policy_shock.png` | replication of Figure 3 |
| `output/fig_surprise_series.png` | the monthly carbon policy surprises |
| `output/fig_shock_check.png` | replicated shock against Känzig's published shock |
| `output/irf_carbon_policy_shock.csv` | responses by horizon, with bands and the uncorrected OLS estimate |
| `output/shock_series.csv` | surprise, replicated shock and published shock by month |
| `output/results_summary.txt` | first-stage statistics and peak responses, side by side with the paper |
| `output/check_shock_correlation.txt` | the tests behind the note on the shock series |
| `output/sessionInfo.txt` | R and package versions of the last run |

## Next: three extensions with the course's tools

1. **Add a factor (FAVAR).** Principal components of a large panel (FRED-MD, with ALFRED vintages as a robustness check) are added to the VAR.
2. **Estimate by ridge.** The identification is unchanged, but each VAR equation is estimated by ridge regression. Done: code, figures and results in [`extensions/`](extensions/README.md).
3. **Nonlinear local projections.** Polynomials in the surprise and a random forest test whether the response depends on the size and sign of the shock, and on the state of the economy.

## Data and credit

All data come from Diego Känzig's repository and are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). They are stored in `data/raw/`, as published in his repository at commit `d5d1e4c` (5 May 2026). `data/manifest.csv` gives, for each file, its address at that commit, the date it was retrieved and its MD5 and SHA-256 checksums. The scripts check every file against the manifest before using it, and download a missing file from the same commit. Please cite:

> Känzig, Diego R. *The Unequal Economic Consequences of Carbon Pricing.* NBER Working Paper 31221. https://doi.org/10.3386/w31221
