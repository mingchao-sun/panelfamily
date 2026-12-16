# Fixed Effects

Removes the unit effects by the within transformation (demeaning each unit), and optionally the period effects too. The slopes come from variation within units only, so time-invariant regressors cannot be estimated.

## Sample data

Open *Data Library > Panel Data Family > Simulated panel (unbalanced)*. Unit `firm`, time `year`, dependent variable `y`, regressors `x1` and `x2`. Keep the default *Unit effects*.

Expected: 603 observations in 59 units (firm 7 has one period and is dropped); `x1` 0.508 (s.e. 0.028), `x2` -0.348 (s.e. 0.027); within R² 0.457; F test for the unit effects 14.52 with 58 and 542 degrees of freedom, p < .001.

With the balanced panel and *Unit and time effects (two-way)*: `x1` 0.493 (s.e. 0.025), `x2` -0.341 (s.e. 0.025); F test 17.42.

## Options

- **Effects**: unit effects, or unit and time effects (two-way).
- **Weights (optional)**: weighted within estimator for unit effects. Not available with two-way effects.
- **Standard errors**: the default is clustered by unit. Classical, robust and two-way clustering are also available.
- **Confidence level**.

## Reading the results

- *Within R²* is the fit of the demeaned model. *Between R²* and *Overall R²* are reported for comparison (Stata convention).
- The *F test for the effects* compares the fixed effects model with pooled OLS. A large F supports unit effects.
- The intercept is absorbed by the unit effects and is not reported.
- Units observed in one period are dropped, and the note says how many rows were removed.
