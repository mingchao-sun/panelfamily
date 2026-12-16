# Panel Structure and Variation

Describes the panel before any model: how many units and periods, whether it is balanced, where the gaps are, and how much of each variable varies between units and within units. Run it first.

## Sample data

Open *Data Library > Panel Data Family > Simulated panel (unbalanced)*. Unit `firm`, time `year`, variable `y`.

Expected: 60 units, 12 periods, 604 observations; 116 missing unit-period cells; 49 units with gaps; one unit observed in one period. Within SD 0.86, between SD 1.15.

## Options

- **Unit (entity)** and **Time**: the panel identifiers.
- **Variables**: any numeric variables; each gets a row in the variation table.

## Reading the results

- *Balanced panel*: Yes only when every unit has the same number of periods and no gap.
- *Units with gaps*: units with a missing period between their first and last observation. The first few are listed.
- *Units observed in one period*: they carry no information for the unit effects in fixed effects models.
- *Within SD* and *Between SD*: the variation of the unit means and of the deviations from them. A variable with a small within SD cannot be estimated with fixed effects.
