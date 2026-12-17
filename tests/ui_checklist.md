# panelfamily: checklist for testing in jamovi

Menu: Panel. Install: `jmvtools::install(home = "C:/Program Files/jamovi 28.17.0.0")`, then restart jamovi.
Open sample data from File > Open > Data Library > Panel Data Family. Use the balanced panel for the first pass of each analysis, then the unbalanced one.
Defaults: classical standard errors for Pooled OLS, clustered by unit for Fixed Effects, Random Effects and Compare Estimators; 95% level.

## 1. Panel Structure and Variation
Dataset: Simulated panel (unbalanced). Unit `firm`, time `year`, variables `y`.
Expect: 60 units, 12 periods, 604 observations; Balanced panel No; 116 missing unit-period cells; 49 units with gaps; 1 unit observed in one period; within SD 0.862, between SD 1.146.
Then: Dataset balanced: Balanced panel Yes, no gaps. Add `x1`, `x2` to Variables: a row each. Messages: no unit variable -> hint "Select the unit variable"; unit and time the same variable -> message.

## 2. Pooled OLS
Dataset: Simulated panel (balanced). Unit `firm`, time `year`, dependent `y`, regressors `x1`, `x2`.
Expect: `x1` 0.830, `x2` -0.341, intercept 0.965; R² 0.482; 720 observations. Classical s.e. of `x1` 0.035.
Then: Standard errors "Clustered by unit": `x1` s.e. 0.057, the note gives the clusters (60) and df. "Clustered by time": note gives 12 clusters. "Two-way clustered": note gives the smaller number of clusters less one. HC0 to HC3 change the s.e. slightly. Time fixed effects on -> note "Time fixed effects are included (11 dummies)", coefficients not shown. Weights: a positive numeric variable (for example one you add to the data as `w = 1 + x2^2`) -> results change. Weights `x2`, which has negative values -> message "The weights must be positive".
Messages: no regressors -> "Select at least one regressor"; dependent also a regressor -> message; no complete rows -> message.

## 3. Fixed Effects
Dataset: Simulated panel (unbalanced). Defaults: Effects "Unit effects", s.e. clustered by unit.
Expect: 603 observations, 59 units; note "1 unit(s) observed in one period were dropped (1 row(s))"; `x1` 0.508 (s.e. 0.028), `x2` -0.348 (s.e. 0.027); within R² 0.457; F test 14.52 (58 and 542 df). Intercept not reported; note says it is absorbed.
Then: Dataset balanced, Effects "Unit and time effects (two-way)": `x1` 0.493 (s.e. 0.025), F 17.42 (59 and 647 df). Weights with two-way effects -> message "Weights are not supported with two-way fixed effects". Weights (`w`) with unit effects: a different estimate; note "Weighted within estimator". Standard errors "Clustered by time" and "Two-way clustered" run.
Messages: a time-invariant regressor (e.g. a dummy constant within each firm) -> message "does not vary within the groups"; duplicate firm-year row -> message naming unit and period.

## 4. Random Effects
Dataset: Simulated panel (unbalanced). Defaults: Variance components Swamy-Arora, clustered by unit.
Expect: `x1` 0.565 (s.e. 0.028), `x2` -0.349 (s.e. 0.028); idiosyncratic SD 0.670, unit effect SD 0.539, ρ 0.393; θ between 0.221 and 0.662; Wald χ² 782.3 with 2 df.
Then: Variance components "Wallace-Hussain": estimates change slightly, note says the method. Standard errors classical: `x1` s.e. changes. Messages: a time-invariant regressor is allowed here (no error); the note says units observed in one period are kept.

## 5. Specification Tests
Dataset: Simulated panel (unbalanced). Dependent `y`, regressors `x1`, `x2`; all tests on.
Expect: Breusch-Pagan 612.8 (p < .001, all 604 rows); Honda 24.75; groupwise heteroskedasticity 474.42 with 59 df, p < .001 (matches Stata `xttest3` on the 603 rows after dropping the single-period unit; the note on over-rejection should appear); Wooldridge within F 0.166 (1 and 58 df), p 0.69; Wooldridge first-difference (xtserial form) F 0.375 (1 and 58 df), p 0.54, coefficient -0.468 against -0.5; Hausman 67.02 (2 df, absolute value; Stata -67.00), p < .001; Mundlak 125.2 (2 df), p < .001; the Mundlak gamma rows show the unit means of `x1` 1.097 and `x2` 0.048.
Then: Effects tested "Unit and time effects (two-way)" with the balanced dataset: Breusch-Pagan row changes label to "unit and period effects"; "Honda" row changes label. Untick Groupwise heteroskedasticity -> its row disappears. Untick all but Hausman -> one row. Variance components Wallace-Hussain: Hausman changes slightly.
Messages: no regressors -> "Select at least one regressor"; time-invariant regressor -> message for the fixed effects tests; a single unit -> "The tests need at least two units".

## 6. Compare Estimators
Dataset: Simulated panel (unbalanced). Dependent `y`, regressors `x1`, `x2`.
Expect: Fit: pooled 603 observations, 59 units, R² 0.490, sigma 1.018; fixed effects R² 0.457 (within); random effects R² 0.481. Compare: `x1` pooled 0.827, fixed 0.508, random 0.565; `x2` -0.348, -0.348, -0.349. The note about the 1 dropped unit appears. Forest plot shows three blocks of two lines with intervals; the legend is at the bottom right and does not cover data.
Then: Standard errors classical, forest plot off (the image disappears); Variance components Wallace-Hussain; level 90 narrows the intervals.
Messages: time-invariant regressor -> message; only one unit -> "The comparison needs at least two units".

## Cross-cutting
- Every analysis: Missing values in a regressor -> note with the number of rows left out.
- Change the unit variable to a nominal (text) variable, e.g. `firm` as a factor: the estimates should match the numeric version; check that the Fit and Compare tables agree.
- Results show notes about the sample and the estimation. The method descriptions are in the docs folder (Help), not in the results.
