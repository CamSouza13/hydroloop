# hydroloop

Mass-balance tools for hydroponic and vertical farming systems.

Status: version 0.1.0. Not published to PyPI. The nutrient calculations are validated against the published Hoagland solution. The other modules are checked by hand calculation only.

## Install

```
pip install -e ".[test]"
pytest
```

Requires Python 3.10 or later, NumPy, SciPy, pandas, and `closedloop`.

## Modules

### `hydroloop.nutrients`

```python
import hydroloop as hl

# What a recipe delivers, in mg/L of each element
hl.recipe_composition({"potassium nitrate": 0.5055, "calcium nitrate tetrahydrate": 1.1807})

# Salt masses that meet element targets
recipe = hl.solve_recipe({"N": 210, "K": 235, "Ca": 200, "P": 31, "S": 64, "Mg": 48},
                         ["potassium nitrate", "calcium nitrate tetrahydrate",
                          "magnesium sulfate heptahydrate", "monopotassium phosphate"])
recipe.salts_g_per_l, recipe.error_mg_l, recipe.untargeted_mg_l

# Cation and anion charge of a solution analysis
hl.charge_balance({"K+": 6, "Ca^2+": 5, "Mg^2+": 2, "NO3-": 15, "H2PO4-": 1, "SO4^2-": 2}).imbalance_percent

# Uptake between two lab assays, and days until a nutrient runs low
rates = hl.uptake_rates(assays, volume_l=100, additions=additions)
hl.days_to_threshold(current_mg_l=150, floor_mg_l=50, uptake_mg_day=rates.loc["N", "uptake_mg_day"], volume_l=100)
```

`SALTS` lists ten common fertilizer salts. Any formula the parser accepts can be used in place of a name. The solver uses non-negative least squares, so an exact fit is not always possible. Check `error_mg_l`.

The depletion tracker works from lab assays of each element. It does not infer individual ions from EC or pH, because that relation depends on the full solution composition.

### `hydroloop.light`

```python
b = hl.light_budget(ppfd_umol_m2_s=500, photoperiod_h=16, lamp_efficacy_umol_per_j=2.5, rue_g_per_mol=0.59)
b.dli_mol_m2_day, b.energy_kwh_m2_day, b.biomass_g_m2_day, b.biomass_g_per_kwh
```

Lamp efficacy and radiation use efficiency are required inputs. State whether the efficiency is per incident or per absorbed photon and set `absorbed_fraction` to match.

### `hydroloop.water`

`water_balance` closes the water budget over a period: make-up water in, water leaving in the harvest, discharge, and change in storage. The remainder is water lost as vapor or leaks. With transpiration and condensate volumes it also reports the recovery fraction.

### `hydroloop.schedule`

`stagger` divides a growing area among equal plantings so that harvests arrive at a steady interval, and returns the planting calendar.

### Reservoir correction

```python
c = hl.correction(current_mg_l={"N": 150, "K": 170}, targets_mg_l={"N": 210, "K": 235},
                  salts=["potassium nitrate", "calcium nitrate tetrahydrate"], volume_l=100)
c.salts_g, c.after_mg_l, c.error_mg_l, c.excess_mg_l, c.untargeted_mg_l
```

Overshoot counts as error, so a salt that would push another element past its target is used sparingly. Salts cannot lower a concentration: an element above target is reported in `excess_mg_l`.

## Nutrient manager (browser)

`web/index.html` takes two lab assays, targets, and floors. It reports uptake, days until each element reaches its floor, and the salt additions for the whole reservoir. `web/nutrients.js` is a port of the nutrient functions with its own non-negative least squares solver. `tests/test_web_nutrients.py` compares it with the Python package and with SciPy.

## Validation

- The four stock solutions of Hoagland solution (1) have the tabulated masses per litre (202, 472, 493, and 136 g/L), computed from the salt formulas.
- The recipe at 5, 5, 2, and 1 mmol/L gives N 210, K 235, Ca 200, P 31, S 64, and Mg 48.6 mg/L, matching the published element concentrations.
- The solver recovers that recipe from the element targets to within 1.5 percent. The targets are rounded values, so an exact match is not expected.
- The same recipe carries 20 meq/L of cations and 20 meq/L of anions.

## Limits

- No EC or pH prediction, no ion-specific uptake model, and no micronutrients in the salt list.
- The light model is linear in light. It ignores light saturation, temperature, and carbon dioxide.
- The schedule assumes equal cohorts and a fixed cycle length.

## Reference

Hoagland, D. R., and D. I. Arnon. 1950. The water-culture method for growing plants without soil. California Agricultural Experiment Station Circular 347. Values used here were taken from summaries of this circular.

## License

MIT.
