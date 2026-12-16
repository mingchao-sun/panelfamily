# Random Effects

Treats the unit effects as random: GLS after quasi-demeaning each unit by a factor θ. Time-invariant regressors can be estimated, which fixed effects cannot do. It is consistent only when the unit effects are uncorrelated with the regressors; use *Specification Tests* to check this.

## Sample data

Open *Data Library > Panel Data Family > Simulated panel (unbalanced)*. Unit `firm`, time `year`, dependent variable `y`, regressors `x1` and `x2`.

Expected (Swamy-Arora, clustered by unit): `x1` 0.565 (s.e. 0.028), `x2` -0.349 (s.e. 0.028); idiosyncratic SD 0.670, unit effect SD 0.539, ρ 0.393; θ between 0.22 and 0.66; Wald χ² 782.3 with 2 df.

## Options

- **Variance components**: Swamy-Arora (within and between residuals) or Wallace-Hussain (quadratic forms of the pooled OLS residuals). Swamy-Arora is the default. Wallace-Hussain is the alternative used by `plm` with `random.method = "walhus"`; the module reproduces that package for both balanced and unbalanced panels.
- **Standard errors**: default clustered by unit; classical, robust and two-way clustering also available.
- **Confidence level**.

## Reading the results

- *Unit effect SD* and *Idiosyncratic SD* are the estimated variance components. ρ is the share of the variance due to the unit effects.
- θ close to 1 means the model is close to pooled OLS for that unit; close to 0 means close to fixed effects.
- If the estimated unit-effect variance is negative it is set to zero and the random effects estimator equals pooled OLS. The note says so.
- Units observed in one period are kept here: they inform the between variation that random effects uses.
