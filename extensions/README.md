# Extensions

Extensions of the replication of Känzig, "The Unequal Economic Consequences of Carbon Pricing".
All of them start from the same VAR and the same identification as `replicate_kanzig.R`
(VAR(6) in levels, 1999M01–2019M12, carbon policy surprise as instrument, shock normalised to
raise HICP energy by 1% on impact).

| File | What it is |
|---|---|
| `var_tools.R` | Shared tools: data loading (with the manifest check), OLS VAR, identification, responses, moving-block bootstrap, ridge VAR |
| `ext2_ridge.R` | Extension 2: the VAR re-estimated by ridge regression |
| `output/ridge/` | Figures, tables and `summary.txt` written by `ext2_ridge.R` |

Run from the repository's root folder:

```sh
Rscript extensions/ext2_ridge.R              # 10,000 bootstrap draws, about 5 minutes
EXT_NBOOT=500 Rscript extensions/ext2_ridge.R   # quick test
```

The script first checks that its OLS VAR gives exactly the responses of `replicate_kanzig.R`
(`output/irf_carbon_policy_shock.csv`), then stops if not.

## Extension 2: ridge VAR

### Specification

Each equation is shrunk towards a random walk, y_t = y_t−1 + u_t (the idea of the Minnesota
prior). In equation i we regress the monthly change Δy_it on the same regressors as the VAR and
penalise the lag coefficients:

    min  Σ_t (Δy_it − c_i − d_i D_t − x_t' b_i)²  +  λ Σ_j (sd_j · b_ij)²

then add 1 back to the own first lag. The lag columns are standardised (sd_j), so the penalty
does not depend on units; the constant and the 2011–12 dummy are not penalised. λ = 0 is OLS;
λ → ∞ is a random walk with drift.

**Penalty.** One λ for the whole system, chosen by generalised cross-validation (GCV): the λ that
minimises the mean over the 8 equations of GCV_i(λ)/GCV_i(0). This is the analogue of the single
overall tightness of a Minnesota prior. Identification, bootstrap and responses are then exactly as
in the replication, with the ridge estimator (same λ) in place of OLS in every bootstrap draw.

**Why not one λ per equation?** Each equation's own GCV minimum gives a VAR whose largest root is
1.09: it is explosive and the responses diverge (`fig7_variants.png`). Shrinking equations by very
different amounts breaks the balance between them that keeps the OLS VAR just below a unit root.
With a common λ the largest root stays at 0.998, as with OLS. A second stable variant, which
leaves the levels part of the VAR free and shrinks only the short-run dynamics (the VAR written as
Δy_t = c + Π y_t−1 + Σ Γ_l Δy_t−l, ridge on the Γ_l), is reported as a robustness check.

### Outputs (`output/ridge/`)

| Figure | Question |
|---|---|
| `fig1_gcv_lambda.png` | Which penalty does GCV choose, equation by equation and for the system? |
| `fig2_irf_ols_vs_ridge.png` | Do the responses to the carbon policy shock change? |
| `fig3_band_width_ratio.png` | Are the bands narrower? |
| `fig4_penalty_sensitivity.png` | How do the responses move from OLS (λ = 0) to 100× the GCV choice? |
| `fig5_coefficients.png` | What does ridge do to the 384 lag coefficients, and to the VAR's persistence? |
| `fig6_forecast_rmse.png` | Does ridge forecast better out of sample (2013–2019)? |
| `fig7_variants.png` | One penalty per equation (explosive) and shrinking only the short-run dynamics |

Tables: `gcv_curves.csv`, `gcv_system.csv`, `lambda_gcv.csv`, `irf_ols_vs_ridge.csv`,
`band_width_ratio.csv`, `penalty_sensitivity.csv`, `coefficients.csv`, `forecast_rmse.csv`,
`variants.csv`; all numbers in `summary.txt`.

### Results

All numbers from `output/ridge/summary.txt` (10,000 bootstrap draws per estimator).

**1. Penalty.** GCV chooses λ = 1.41: each equation keeps 26.8 effective parameters out of 50.
Against OLS, GCV falls by 5% on average. It falls in six equations, by up to 12% (two-year rate)
and 11% (HICP). It rises in two: GHG emissions (+9%, whose own optimum is almost OLS) and oil
(+1%).

**2. The VAR changes a lot, the responses much less.** The median standardised distance of the
lag coefficients from the random walk falls from 1.14 (OLS) to 0.20 (ridge). The large OLS
coefficients of opposite signs on neighbouring lags come from collinear lags in levels, and ridge
removes them (`fig5`). Persistence is unchanged: largest root 0.9981 against 0.9979. The responses
keep the paper's signs and timing, and the ridge ones are smoother:

| Trough, shock raising HICP energy by 1% | OLS | Ridge |
|---|---|---|
| GHG emissions (%) | −0.59 (month 12) | −0.43 (month 11) |
| Industrial production (%) | −0.67 (month 15) | −0.60 (month 12) |
| Stock prices (%) | −2.13 (month 5) | −1.98 (month 5) |

The ridge responses lie inside the OLS 68% bands at every horizon, for all eight variables (`fig2`). The largest
differences are in HICP energy, whose response dies out after about 12 months instead of 24, in
oil (+1.3% on impact instead of +3.6%) and in the two-year rate, whose early rise disappears.

**3. Bands.** Ridge bands are 21–37% narrower than OLS bands: 68% band width ratios from 0.63
(oil) to 0.79 (HICP), 0.67 for industrial production and 0.71 for GHG emissions. Part of the
narrowing comes from shrinkage itself: with a fixed λ, the bands do not include the uncertainty
about λ, nor the bias towards the random walk.

**4. Sensitivity.** The responses move smoothly with λ (`fig4`). At 0.1× they stay close to OLS;
from the GCV choice on, the response of energy prices becomes more persistent and the others
flatten: at 100× the fall in GHG emissions is about −0.25% and almost constant, as the VAR is then
close to a random walk. Signs do not change for the main variables.

**5. Forecasts, 2013–2019.** Ridge beats OLS at one month for all eight variables (RMSE ratios
0.75–0.97) and at three months for seven of eight. At twelve months it is better for five and
slightly worse for GHG (1.02), the two-year rate (1.06) and oil (1.09).

**6. The cost: a weaker instrument.** The first stage falls from F = 16.85 (R² = 2.38%) to
F = 9.32 (R² = 1.86%). Ridge puts more of the energy price's predictable movements into the
residual, and the carbon surprise explains less of it. An F below 10 is the usual weak-instrument
warning, so ridge bands should be read with that in mind.

**7. Variants.** One λ per equation is explosive (largest root 1.092; stock prices at −7.2% and
falling after 36 months), so it is rejected. Shrinking only the short-run dynamics (Π free) is
stable (root 0.996) and gives responses close to the main ones for GHG (−0.41) and industrial
production (−0.73), but a larger fall in stocks (−2.51) and a negative energy response after 6
months.

**In short:** ridge shrinks the VAR's coefficients a lot and tightens the bands by about a third,
but the responses to a carbon policy shock change only a little: smaller and shorter-lived effects
on emissions and output, and no change in sign. The paper's conclusions do not depend on the OLS
estimator. The price is a weaker first stage.
