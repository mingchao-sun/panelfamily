# Specification Tests

Tests on the pooled OLS, fixed effects and random effects residuals, which help choose between the three estimators.

## Sample data

Open *Data Library > Panel Data Family > Simulated panel (unbalanced)*. Unit `firm`, time `year`, dependent variable `y`, regressors `x1` and `x2`. Default options: all six tests.

Expected: Breusch-Pagan LM 612.8 (p < .001; all 604 rows, as Stata `xttest0`) and Honda 24.75 (p < .001), so unit effects are present; groupwise heteroskedasticity 474.42 with 59 df (p < .001; matches Stata `xttest3` on the same 603 rows, after the single-period unit is dropped; but see the note below on over-rejection); Wooldridge F 0.166 with 1 and 58 df (p = 0.69, no serial correlation); the first-difference form (as Stata `xtserial`) gives F 0.375 with 1 and 58 df (p = 0.54); Hausman χ² 67.02 with 2 df (p < .001; absolute value, as in plm; Stata's default gives -67.00); Mundlak robust Hausman χ² 125.2 with 2 df (p < .001).

## Options

- **Breusch-Pagan LM test**: effects tested (unit, time, or both), and the variance components method for the two-way version.
- **Wooldridge test for serial correlation**: two rows, both testing H0 of no first-order serial correlation. The *within* row uses the within (FE) residuals and the null −1/(T−1), as in plm. The *first-difference* row follows Stata `xtserial` (Drukker, 2003): the residuals of the first-differenced regression are regressed on their lag and tested against −0.5. The two statistics differ and need not agree; use the one your reference software uses.
- **Hausman test**: classical covariances (fixed against random effects).
- **Mundlak robust Hausman test**: adds the unit means of the regressors to a pooled regression and tests their coefficients, with unit-clustered errors.
- **Groupwise heteroskedasticity**: modified Wald test on the fixed effects residuals.

## Reading the results

- *Breusch-Pagan* and *Honda* test H0: no unit (or time) effects, so pooled OLS is adequate. Honda uses the same LM statistic as a one-sided normal test.
- *Wooldridge* tests H0: no first-order serial correlation in the idiosyncratic errors.
- *Hausman* tests H0: the random effects estimator is consistent. If the difference of the covariance matrices is not positive definite, the statistic uses its absolute value; the note says so, and the Mundlak test is more reliable.
- *Mundlak* is the robust version of the Hausman test: it stays valid under heteroskedasticity and serial correlation. Prefer it when the classical Hausman result is doubtful.
- *Groupwise heteroskedasticity* tests H0: one error variance for all units. The statistic is the one used by Stata's `xttest3`. With few periods per unit it rejects too often even when the errors are homoskedastic (in a simulated balanced panel with 60 units and 12 periods the mean was about 245, against 60 under the null), so read a rejection with care and check it against the other tests.
- The tests need at least two units; a regressor that does not vary within units is an error for the tests that use fixed effects.
