# Compare Estimators

Runs pooled OLS, fixed effects and random effects on the same sample, and shows the coefficients side by side with a forest plot.

## Sample data

Open *Data Library > Panel Data Family > Simulated panel (unbalanced)*. Unit `firm`, time `year`, dependent variable `y`, regressors `x1` and `x2`.

Expected: `x1` is 0.827 pooled, 0.508 fixed and 0.565 random effects; `x2` is -0.348, -0.348 and -0.349. The pooled OLS coefficient is well above the fixed effects coefficient, which is the sign of the positive correlation between `x1` and the firm effect. The sample is 603 observations in 59 units, because firm 7 (single period) is dropped so that all three models use the same rows.

## Options

- **Standard errors**, **Variance components** and **Confidence level**: as in the separate analyses.
- **Forest plot**: the coefficients of the three estimators with their intervals.

## Reading the results

- The *Fit* table gives the sample, units, R² and residual SD of each model. R² is overall for pooled OLS and random effects, within for fixed effects.
- Large differences between the pooled and fixed effects slopes suggest that the unit effects matter. Then use *Specification Tests* to choose between fixed and random effects.
- The Hausman test shown here uses classical covariances; see *Specification Tests* for the robust Mundlak version.
