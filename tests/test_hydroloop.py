from datetime import date

import pandas as pd
import pytest

import hydroloop as hl
from closedloop.chem import molar_mass

# Hoagland solution (1) as tabulated from Hoagland and Arnon: 2 M KNO3 at
# 2.5 mL/L, 2 M Ca(NO3)2.4H2O at 2.5 mL/L, 2 M MgSO4.7H2O at 1 mL/L, and
# 1 M KH2PO4 at 1 mL/L, giving 5, 5, 2, and 1 mmol/L.
HOAGLAND_MMOL = {"potassium nitrate": 5.0, "calcium nitrate tetrahydrate": 5.0,
                 "magnesium sulfate heptahydrate": 2.0, "monopotassium phosphate": 1.0}
HOAGLAND_G_L = {s: mmol * molar_mass(hl.SALTS[s]) / 1000.0 for s, mmol in HOAGLAND_MMOL.items()}
# Published element concentrations for the same solution.
HOAGLAND_PPM = {"N": 210, "K": 235, "Ca": 200, "P": 31, "S": 64, "Mg": 48}


def test_stock_masses_match_published_table():
    # 2 M KNO3 is tabulated as 202 g/L, 2 M MgSO4.7H2O as 493 g/L, 1 M KH2PO4 as 136 g/L.
    assert 2 * molar_mass("KNO3") == pytest.approx(202, abs=0.5)
    assert 2 * molar_mass(hl.SALTS["magnesium sulfate heptahydrate"]) == pytest.approx(493, abs=0.5)
    assert molar_mass("KH2PO4") == pytest.approx(136, abs=0.5)
    assert 2 * molar_mass(hl.SALTS["calcium nitrate tetrahydrate"]) == pytest.approx(472, abs=0.5)


def test_recipe_composition_reproduces_hoagland_concentrations():
    got = hl.recipe_composition(HOAGLAND_G_L)
    for element, ppm in HOAGLAND_PPM.items():
        assert got[element] == pytest.approx(ppm, abs=0.7), element


def test_solver_recovers_hoagland_recipe_from_element_targets():
    recipe = hl.solve_recipe(HOAGLAND_PPM, HOAGLAND_MMOL)
    for salt, mmol in HOAGLAND_MMOL.items():
        got = 1000.0 * recipe.salts_g_per_l[salt] / molar_mass(hl.SALTS[salt])
        assert got == pytest.approx(mmol, rel=0.015), salt
    assert recipe.max_relative_error < 0.015
    assert recipe.untargeted_mg_l == {}


def test_hoagland_charge_balance():
    ions = hl.recipe_ions(HOAGLAND_G_L)
    assert ions["NO3-"] == pytest.approx(15.0) and ions["K+"] == pytest.approx(6.0)
    cb = hl.charge_balance(ions)
    assert cb.cations_meq_l == pytest.approx(20.0)
    assert cb.anions_meq_l == pytest.approx(20.0)
    assert abs(cb.imbalance_percent) < 1e-9


def test_charge_imbalance_is_reported():
    cb = hl.charge_balance({"K+": 6.0, "Ca^2+": 5.0, "NO3-": 12.0})
    assert cb.imbalance_percent == pytest.approx(100 * (16 - 12) / 28)
    with pytest.raises(ValueError):
        hl.charge_balance({"KNO3": 1.0})


def test_solver_reports_untargeted_elements_and_unreachable_targets():
    r = hl.solve_recipe({"K": 100.0}, ["potassium chloride"])
    assert r.achieved_mg_l["K"] == pytest.approx(100.0)
    assert r.untargeted_mg_l["Cl"] == pytest.approx(100.0 * 35.45 / 39.098)
    with pytest.raises(ValueError, match="supplies Mg"):
        hl.solve_recipe({"Mg": 10.0}, ["potassium nitrate"])


def test_uptake_rates_and_depletion():
    assays = pd.DataFrame({"day": [0, 7, 0, 7], "element": ["N", "N", "K", "K"], "mg_l": [210.0, 150.0, 235.0, 200.0]})
    additions = pd.DataFrame({"day": [3], "element": ["N"], "mg": [2000.0]})
    out = hl.uptake_rates(assays, volume_l=100.0, additions=additions)
    assert out.loc["N", "uptake_mg_day"] == pytest.approx((21000 + 2000 - 15000) / 7)
    assert out.loc["K", "uptake_mg_day"] == pytest.approx(3500 / 7)
    assert hl.days_to_threshold(150.0, 50.0, out.loc["N", "uptake_mg_day"], 100.0) == pytest.approx(10000 / (8000 / 7))
    assert hl.days_to_threshold(40.0, 50.0, 100.0, 100.0) == 0.0
    assert hl.days_to_threshold(150.0, 50.0, 0.0, 100.0) == float("inf")


def test_daily_light_integral():
    # 500 umol/m2/s for 16 h is 28.8 mol/m2/day.
    assert hl.daily_light_integral(500, 16) == pytest.approx(28.8)


def test_light_budget():
    b = hl.light_budget(ppfd_umol_m2_s=500, photoperiod_h=16, lamp_efficacy_umol_per_j=2.5, rue_g_per_mol=0.59)
    assert b.energy_kwh_m2_day == pytest.approx(28.8e6 / 2.5 / 3.6e6)       # 3.2 kWh
    assert b.biomass_g_m2_day == pytest.approx(28.8 * 0.59)
    assert b.biomass_g_per_kwh == pytest.approx(0.59 * 2.5 * 3.6)           # independent of light level
    half = hl.light_budget(ppfd_umol_m2_s=500, photoperiod_h=16, lamp_efficacy_umol_per_j=2.5, rue_g_per_mol=0.59, delivery_efficiency=0.5)
    assert half.biomass_g_per_kwh == pytest.approx(b.biomass_g_per_kwh / 2)


def test_water_balance():
    w = hl.water_balance(makeup_l=500.0, fresh_harvest_kg=20.0, harvest_water_fraction=0.95, discharged_l=50.0,
                         storage_change_l=10.0, transpired_l=4000.0, condensate_recovered_l=3600.0)
    assert w.harvest_water_l == pytest.approx(19.0)
    assert w.unaccounted_l == pytest.approx(500 - 19 - 50 - 10)
    assert w.recovery_fraction == pytest.approx(0.9)
    assert w.water_per_kg_fresh == pytest.approx(25.0)
    with pytest.raises(ValueError):
        hl.water_balance(makeup_l=1, fresh_harvest_kg=1, harvest_water_fraction=0.9, transpired_l=10, condensate_recovered_l=20)


def test_stagger():
    s = hl.stagger(cycle_days=35, interval_days=7, total_area_m2=100.0, yield_kg_m2=3.0, start=date(2026, 1, 5), horizon_days=70)
    assert s.cohorts == 5
    assert s.area_per_cohort_m2 == pytest.approx(20.0)
    assert s.harvest_per_interval_kg == pytest.approx(60.0)
    cal = s.calendar
    assert cal.loc[0, "harvested"] == date(2026, 2, 9)
    assert list(cal["bed"].iloc[:6]) == [1, 2, 3, 4, 5, 1]
    # A bed is free again on the day its previous planting is harvested.
    assert cal.loc[5, "planted"] == cal.loc[0, "harvested"]
    assert int(cal["within_horizon"].sum()) == 6


def test_stagger_rounds_cohorts_up():
    s = hl.stagger(cycle_days=30, interval_days=7, total_area_m2=50.0, yield_kg_m2=2.0, start=date(2026, 1, 1), horizon_days=30)
    assert s.cohorts == 5
    with pytest.raises(ValueError):
        hl.stagger(cycle_days=7, interval_days=14, total_area_m2=1, yield_kg_m2=1, start=date(2026, 1, 1), horizon_days=30)


def test_correction_restores_a_depleted_hoagland_solution():
    targets = {"N": 210, "K": 235, "Ca": 200, "P": 31, "S": 64, "Mg": 48.6}
    recipe = {"potassium nitrate": 0.5055, "calcium nitrate tetrahydrate": 1.1807,
              "magnesium sulfate heptahydrate": 0.4930, "monopotassium phosphate": 0.1361}
    full = hl.recipe_composition(recipe)
    current = {el: 0.6 * full[el] for el in targets}
    c = hl.correction(current, {el: full[el] for el in targets}, list(recipe), volume_l=50)
    for salt, grams in recipe.items():
        assert c.salts_g[salt] == pytest.approx(0.4 * grams * 50, rel=1e-6)
    assert max(abs(e) for e in c.error_mg_l.values()) < 1e-6
    assert c.excess_mg_l == {} and c.untargeted_mg_l == {}


def test_correction_reports_excess_and_does_not_feed_it():
    targets = {"N": 210, "K": 235}
    c = hl.correction({"N": 150, "K": 300}, targets, ["potassium nitrate", "calcium nitrate tetrahydrate"], volume_l=10)
    assert c.excess_mg_l == {"K": pytest.approx(65)}
    assert c.salts_g["potassium nitrate"] == pytest.approx(0, abs=1e-9)
    assert c.after_mg_l["N"] == pytest.approx(210, rel=1e-6)
    assert "Ca" in c.untargeted_mg_l


def test_correction_rejects_bad_input():
    with pytest.raises(ValueError, match="no listed salt supplies"):
        hl.correction({"N": 1}, {"N": 10}, ["potassium chloride"], 10)
    with pytest.raises(ValueError, match="missing"):
        hl.correction({}, {"N": 10}, ["potassium nitrate"], 10)
    with pytest.raises(ValueError, match="volume_l"):
        hl.correction({"N": 1}, {"N": 10}, ["potassium nitrate"], 0)
