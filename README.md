# Replication of Känzig, *The Unequal Economic Consequences of Carbon Pricing*

Group project for **Macroeconometrics and Machine Learning** (A. Simoni, ENSAE Paris, 2026–2027).

This repository replicates the baseline proxy SVAR of Känzig ([NBER WP 31221](https://doi.org/10.3386/w31221), conditionally accepted at the *American Economic Review*), that is Figure 3 of the paper: the response of the euro-area economy to a carbon policy shock identified with high-frequency surprises in EU carbon futures. It is the starting point for three extensions (below).

## Run it

One file does everything: it downloads the data, estimates the model and writes all results.

```r
# R >= 4.1, from this folder (packages readxl and ggplot2 are installed if missing)
source("replicate_kanzig.R")
```

or, in a terminal opened in this folder:

```bash
Rscript replicate_kanzig.R
```

A full run (10,000 bootstrap draws) takes about a minute. For a quick test: `KANZIG_NBOOT=500 Rscript replicate_kanzig.R`.

## What the script does

| Step | Paper (Sections 3.1–3.2) | Script |
|---|---|---|
| Data | 8 euro-area monthly series, 1999M01–2019M12 | downloaded from [dkaenzig/carbonpolicyshocks](https://github.com/dkaenzig/carbonpolicyshocks) |
| Variables | HICP energy, GHG emissions, HICP, industrial production, two-year rate, unemployment rate, EUROSTOXX50, Brent deflated by the HICP | same; log levels ×100 except the two rates |
| Model | VAR(6) in levels, constant, dummy for 2011M07–2012M03 | same, OLS |
| Instrument | monthly carbon policy surprise, set to zero before 2005 | same |
| Identification | 2SLS of the residuals on the HICP energy residual, instrumented by the surprise; energy +1% on impact | same |
| Inference | residual-based moving-block bootstrap (Jentsch and Lunsford, 2019), 10,000 draws, 68% and 90% bands | same; block length 20 |
| Small-sample bias | correction following Hall (1992) | bootstrap bias correction of the responses: 2 × OLS − bootstrap mean |

## Results

![Replication of Figure 3](output/fig3_irf_carbon_policy_shock.png)

| | Replication | Paper |
|---|---|---|
| First stage: robust F-statistic | **16.85** | 16.85 |
| First stage: R² | **2.38%** | 2.38% |
| Correlation with Känzig's published shock series | **0.995** | — |
| GHG emissions, trough | −0.71% (month 15) | about −0.75% |
| Industrial production, trough | −0.83% (month 16) | nearly −1% |
| HICP, peak | +0.18% | nearly +0.2% |
| Unemployment rate, peak | +0.14 pp (month 27) | about +0.15 pp |
| Stock prices, trough | −2.26% (month 5) | nearly −3% |

The first stage and the shock series match the paper exactly or almost exactly ([`output/fig_shock_check.png`](output/fig_shock_check.png)). The responses have the paper's shapes and timing, and lie within its bands. Peaks are slightly smaller, most visibly for stock prices.

**Why it is not an exact match.** Känzig's public repository holds the data but not the code. Two choices are therefore ours:
- **Bias correction.** The paper says only "small-sample bias correction, following Hall (1992)". We correct the responses by the bootstrap estimate of their bias. A Kilian (1998)-type correction of the VAR coefficients gave responses that were too persistent.
- **Block length.** We use 20, from the rule `round(5.03 * T^(1/4))`.

The uncorrected OLS responses are in the CSV (`point_ols`), and `KANZIG_BIAS=none` turns the correction off. The author's own code is in his replication package on [openICPSR](https://doi.org/10.3886/E246171V1).

## Why the shock correlation is 0.995 and not 1

[`checks/shock_correlation_check.R`](checks/shock_correlation_check.R) tests this; results are in [`output/check_shock_correlation.txt`](output/check_shock_correlation.txt).

- **The VAR is the same as Känzig's.** His published shock is an exact linear combination of our eight VAR residuals: the regression R² is 1.000000. The data, the sample, the lags, the dummy and the residuals are therefore identical.
- **Only the impact vector differs slightly.** Rebuilding the shock from our residuals requires a slightly different impact vector, mostly for stock prices (−0.65 against our −0.55) and industrial production (−0.18 against −0.21). These gaps are at most 0.2 bootstrap standard deviations, so they are negligible.
- **Several explanations are ruled out.** None of these changes brings the correlation closer to 1: the variance estimator, the identification sample, deflating Brent, the 2023 surprise series, residuals from a bias-corrected VAR, or a bias-corrected or bootstrap-median impact vector. Dropping the crisis dummy (0.983) or using 12 lags (0.80) moves it further away, which confirms the baseline specification.
- **The gap is pure noise**: it has no autocorrelation and is the same before and after 2005. The published shock was most likely computed in a slightly different run of the author's code. Its exact cause cannot be identified without that code.

## Output files

| File | Content |
|---|---|
| `output/fig3_irf_carbon_policy_shock.png` | replication of Figure 3 |
| `output/fig_surprise_series.png` | the monthly carbon policy surprises |
| `output/fig_shock_check.png` | replicated shock against Känzig's published shock |
| `output/irf_carbon_policy_shock.csv` | responses by horizon, with bands and the uncorrected OLS estimate |
| `output/shock_series.csv` | surprise, replicated shock and published shock by month |
| `output/results_summary.txt` | first-stage statistics and peak responses, side by side with the paper |
| `output/sessionInfo.txt` | R and package versions of the last run |

## Next: three extensions with the course's tools

1. **Add a factor (FAVAR):** principal components of a large panel (FRED-MD, with ALFRED vintages as a robustness check) added to the VAR.
2. **Estimate by ridge:** the same identification, with each VAR equation estimated by ridge regression.
3. **Nonlinear local projections:** polynomials in the surprise and a random forest, to see whether the response depends on the size, the sign and the state of the economy.

## Data and credit

All data come from Diego Känzig's repository and are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). They are downloaded at run time and not stored here. Please cite:

> Känzig, Diego R. *The Unequal Economic Consequences of Carbon Pricing.* NBER Working Paper 31221. https://doi.org/10.3386/w31221
