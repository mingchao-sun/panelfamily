# Sample data

Two simulated panels, both in *Data Library > Panel Data Family*.

## Simulated panel (balanced)

60 firms observed for 12 years (2011 to 2022), 720 rows. `y` depends on `x1` and `x2` and on a firm effect that is correlated with `x1`, so pooled OLS is biased and the fixed effects estimator recovers the slopes.

| Field | Set to |
|---|---|
| Unit | firm |
| Time | year |
| Dependent variable | y |
| Regressors | x1, x2 |

Expected: balanced, 12 periods for every firm; `x1` slope about 0.83 pooled and about 0.49 to 0.51 with fixed effects.

## Simulated panel (unbalanced)

The balanced panel with about 15% of the rows removed at random (604 rows). Firm 7 is observed in 2011 to 2013 only.

Expected: 60 units, 116 missing unit-period cells, 49 units with gaps, 1 unit observed in one period only (Pooled OLS and Random Effects keep it; Fixed Effects drops it).
