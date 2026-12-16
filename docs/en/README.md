# Panel Data Family

Panel data econometrics for jamovi: a balanced or unbalanced panel of units (firms, people, countries) observed over several periods.

| Analysis | Purpose |
|---|---|
| [Panel Structure and Variation](pdesc.md) | Balance, gaps, single-period units, within and between variation. Run it first. |
| [Pooled OLS](pooled.md) | Ignores the panel structure; robust or cluster-robust errors, optional time effects. |
| [Fixed Effects](fe.md) | Within estimator with unit or two-way effects; F test for the effects. |
| [Random Effects](re.md) | Swamy-Arora or Wallace-Hussain GLS; variance components. |
| [Specification Tests](ptests.md) | Breusch-Pagan LM, Honda, groupwise heteroskedasticity, Wooldridge serial correlation, Hausman and Mundlak. |
| [Compare Estimators](pcompare.md) | Pooled, fixed and random effects side by side, with a forest plot. |

Data: [sample data](data.md). Open *Data Library > Panel Data Family*.

## Input

Use the long format: one row per unit and period. Choose the unit variable and the time variable. Each unit may appear once per period; a repeated unit-period pair is an error.

## Standard errors

Each analysis offers classical, heteroskedasticity-robust (HC0 to HC3) and cluster-robust errors (by unit, by time, or two-way). Small-sample corrections follow the usual convention: the cluster-robust variance is multiplied by G/(G-1) times (n-1)/(n-k). Two-way clustering uses the smaller number of clusters for the t distribution.

## Missing values

Rows with a missing value in the unit, time or analysis variables are left out, and the number is reported.
