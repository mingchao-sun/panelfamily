# Pooled OLS

Ordinary least squares on all observations, ignoring the unit structure. It is a benchmark; unit effects usually make it biased when they correlate with the regressors.

## Sample data

Open *Data Library > Panel Data Family > Simulated panel (balanced)*. Unit `firm`, time `year`, dependent variable `y`, regressors `x1` and `x2`.

Expected (classical standard errors): intercept 0.965, `x1` 0.830 (s.e. 0.035), `x2` -0.341 (s.e. 0.039); R² 0.482; 720 observations. With unit-clustered errors the s.e. of `x1` becomes 0.057.

## Options

- **Weights (optional)**: positive weights; each squared residual is multiplied by its weight.
- **Time fixed effects**: adds a dummy for each period. Their coefficients are not shown.
- **Standard errors**: classical, robust (HC0 to HC3), clustered by unit, by time, or two-way.
- **Confidence level**.

## Reading the results

- *R²* is the ordinary R² of the pooled regression.
- Clustered standard errors are much larger than classical ones when the unit effects are large: the observations within a unit are not independent. Use them as the default for panel data.
