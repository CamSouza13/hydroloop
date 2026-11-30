"""Nutrient solution recipes, charge balance, and depletion tracking."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Mapping

import numpy as np
import pandas as pd
from scipy.optimize import nnls

from closedloop.chem import ATOMIC_MASS, molar_mass, parse_formula

__all__ = ["SALTS", "SALT_IONS", "salt_content", "recipe_composition", "Recipe", "solve_recipe",
           "recipe_ions", "ChargeBalance", "charge_balance", "uptake_rates", "days_to_threshold",
           "Correction", "correction"]

#: Common fertilizer salts and their formulas. Hydration water is written in parentheses.
SALTS: dict[str, str] = {
    "potassium nitrate": "KNO3",
    "calcium nitrate tetrahydrate": "Ca(NO3)2(H2O)4",
    "magnesium sulfate heptahydrate": "MgSO4(H2O)7",
    "monopotassium phosphate": "KH2PO4",
    "monoammonium phosphate": "NH4H2PO4",
    "potassium sulfate": "K2SO4",
    "ammonium nitrate": "NH4NO3",
    "calcium chloride dihydrate": "CaCl2(H2O)2",
    "potassium chloride": "KCl",
    "magnesium nitrate hexahydrate": "Mg(NO3)2(H2O)6",
}

#: Ions released per formula unit on full dissociation.
SALT_IONS: dict[str, dict[str, int]] = {
    "potassium nitrate": {"K+": 1, "NO3-": 1},
    "calcium nitrate tetrahydrate": {"Ca^2+": 1, "NO3-": 2},
    "magnesium sulfate heptahydrate": {"Mg^2+": 1, "SO4^2-": 1},
    "monopotassium phosphate": {"K+": 1, "H2PO4-": 1},
    "monoammonium phosphate": {"NH4+": 1, "H2PO4-": 1},
    "potassium sulfate": {"K+": 2, "SO4^2-": 1},
    "ammonium nitrate": {"NH4+": 1, "NO3-": 1},
    "calcium chloride dihydrate": {"Ca^2+": 1, "Cl-": 2},
    "potassium chloride": {"K+": 1, "Cl-": 1},
    "magnesium nitrate hexahydrate": {"Mg^2+": 1, "NO3-": 2},
}
_SKIP = ("H", "O")


def _formula(salt: str) -> str:
    return SALTS.get(salt, salt)


def salt_content(salt: str) -> dict[str, float]:
    """Milligrams of each nutrient element per gram of salt (H and O omitted)."""
    formula = _formula(salt)
    counts, _ = parse_formula(formula)
    mm = molar_mass(formula)
    return {el: 1000.0 * n * ATOMIC_MASS[el] / mm for el, n in counts.items() if el not in _SKIP}


def recipe_composition(salts_g_per_l: Mapping[str, float]) -> dict[str, float]:
    """Element concentrations in mg/L delivered by a recipe given in g/L of each salt."""
    out: dict[str, float] = {}
    for salt, grams in salts_g_per_l.items():
        if grams < 0:
            raise ValueError("salt masses must be non-negative")
        for el, mg in salt_content(salt).items():
            out[el] = out.get(el, 0.0) + mg * grams
    return out


@dataclass(frozen=True)
class Recipe:
    """salts_g_per_l : mass of each salt per litre.
    achieved_mg_l : concentration of every element the recipe delivers.
    error_mg_l : achieved minus target, for the targeted elements.
    untargeted_mg_l : elements delivered that had no target."""

    salts_g_per_l: dict[str, float]
    achieved_mg_l: dict[str, float]
    error_mg_l: dict[str, float]
    untargeted_mg_l: dict[str, float]

    @property
    def max_relative_error(self) -> float:
        return max((abs(e) / (self.achieved_mg_l[el] - e) for el, e in self.error_mg_l.items()
                    if self.achieved_mg_l[el] - e > 0), default=0.0)


def solve_recipe(targets_mg_l: Mapping[str, float], salts: Iterable[str]) -> Recipe:
    """Salt masses that best meet element targets, by non-negative least squares.

    Each element is weighted by the inverse of its target so that small and
    large targets count equally. A target that no listed salt can supply is an
    error. An exact fit is not always possible, so inspect ``error_mg_l``.
    """
    salts = list(salts)
    elements = list(targets_mg_l)
    if any(v <= 0 for v in targets_mg_l.values()):
        raise ValueError("targets must be positive")
    content = [salt_content(s) for s in salts]
    A = np.array([[c.get(el, 0.0) for c in content] for el in elements])
    for el, row in zip(elements, A):
        if not row.any():
            raise ValueError(f"no listed salt supplies {el}")
    b = np.array([targets_mg_l[el] for el in elements], dtype=float)
    x, _ = nnls(A / b[:, None], np.ones(len(b)))
    recipe = {s: float(g) for s, g in zip(salts, x)}
    achieved = recipe_composition(recipe)
    return Recipe(recipe, achieved, {el: achieved.get(el, 0.0) - targets_mg_l[el] for el in elements},
                  {el: v for el, v in achieved.items() if el not in targets_mg_l and v > 0})


def recipe_ions(salts_g_per_l: Mapping[str, float]) -> dict[str, float]:
    """Ion concentrations in mmol/L for a recipe built from salts in ``SALT_IONS``."""
    out: dict[str, float] = {}
    for salt, grams in salts_g_per_l.items():
        if salt not in SALT_IONS:
            raise ValueError(f"no dissociation entry for {salt!r}")
        mmol = 1000.0 * grams / molar_mass(SALTS[salt])
        for ion, n in SALT_IONS[salt].items():
            out[ion] = out.get(ion, 0.0) + n * mmol
    return out


@dataclass(frozen=True)
class ChargeBalance:
    cations_meq_l: float
    anions_meq_l: float

    @property
    def imbalance_percent(self) -> float:
        total = self.cations_meq_l + self.anions_meq_l
        return 100.0 * (self.cations_meq_l - self.anions_meq_l) / total if total else 0.0


def charge_balance(ions_mmol_l: Mapping[str, float]) -> ChargeBalance:
    """Sum cation and anion charge for ion concentrations in mmol/L.

    Ions are written with their charge, for example ``K+``, ``Ca^2+``,
    ``NO3-``, ``SO4^2-``. A solution made only from neutral salts balances
    exactly, so an imbalance in a measured analysis points to a missing ion
    or an analytical error.
    """
    cations = anions = 0.0
    for ion, mmol in ions_mmol_l.items():
        if mmol < 0:
            raise ValueError("concentrations must be non-negative")
        charge = parse_formula(ion)[1]
        if charge == 0:
            raise ValueError(f"{ion!r} carries no charge; write ions with their charge")
        if charge > 0:
            cations += charge * mmol
        else:
            anions += -charge * mmol
    return ChargeBalance(cations, anions)


def uptake_rates(assays: pd.DataFrame, volume_l: float, additions: pd.DataFrame | None = None) -> pd.DataFrame:
    """Net uptake of each element between the first and last assay.

    assays : columns ``day``, ``element``, ``mg_l``.
    volume_l : solution volume, assumed constant.
    additions : optional columns ``day``, ``element``, ``mg`` for nutrient
        added between the first and last assay.

    Returns one row per element with ``uptake_mg_day`` (mass balance:
    start mass plus additions minus end mass, over the elapsed days) and the
    first and last concentrations.
    """
    if volume_l <= 0:
        raise ValueError("volume_l must be positive")
    rows = []
    for element, g in assays.groupby("element"):
        g = g.sort_values("day")
        if len(g) < 2:
            raise ValueError(f"{element} needs at least two assays")
        d0, d1 = float(g["day"].iloc[0]), float(g["day"].iloc[-1])
        added = 0.0
        if additions is not None:
            a = additions[(additions["element"] == element) & (additions["day"] > d0) & (additions["day"] <= d1)]
            added = float(a["mg"].sum())
        m0, m1 = float(g["mg_l"].iloc[0]) * volume_l, float(g["mg_l"].iloc[-1]) * volume_l
        rows.append({"element": element, "days": d1 - d0, "start_mg_l": m0 / volume_l, "end_mg_l": m1 / volume_l,
                     "added_mg": added, "uptake_mg_day": (m0 + added - m1) / (d1 - d0)})
    return pd.DataFrame(rows).set_index("element")


def days_to_threshold(current_mg_l: float, floor_mg_l: float, uptake_mg_day: float, volume_l: float) -> float:
    """Days until a concentration falls to a floor at a constant uptake rate."""
    if volume_l <= 0:
        raise ValueError("volume_l must be positive")
    if current_mg_l <= floor_mg_l:
        return 0.0
    if uptake_mg_day <= 0:
        return float("inf")
    return (current_mg_l - floor_mg_l) * volume_l / uptake_mg_day


@dataclass(frozen=True)
class Correction:
    """salts_g : mass of each salt to add to the whole reservoir.
    after_mg_l : concentration of every element after the addition.
    error_mg_l : concentration after the addition minus target, per targeted element.
    excess_mg_l : targeted elements already above target before the addition.
    untargeted_mg_l : concentration added of elements that had no target."""

    salts_g: dict[str, float]
    after_mg_l: dict[str, float]
    error_mg_l: dict[str, float]
    excess_mg_l: dict[str, float]
    untargeted_mg_l: dict[str, float]


def correction(current_mg_l: Mapping[str, float], targets_mg_l: Mapping[str, float], salts: Iterable[str],
               volume_l: float) -> Correction:
    """Salt additions that bring a reservoir back toward its targets.

    Minimizes the sum of squared relative errors over the targeted elements,
    with non-negative salt masses. Overshoot counts as error, so a salt that
    would push another element above target is used sparingly. Salts can only
    add nutrients: an element already above target stays above it and is
    listed in ``excess_mg_l``. The reservoir volume is assumed unchanged.
    """
    if volume_l <= 0:
        raise ValueError("volume_l must be positive")
    salts = list(salts)
    elements = list(targets_mg_l)
    if any(v <= 0 for v in targets_mg_l.values()):
        raise ValueError("targets must be positive")
    missing = [el for el in elements if el not in current_mg_l]
    if missing:
        raise ValueError(f"current concentration missing for {missing}")
    if any(current_mg_l[el] < 0 for el in elements):
        raise ValueError("concentrations must be non-negative")
    content = [salt_content(s) for s in salts]
    A = np.array([[c.get(el, 0.0) for c in content] for el in elements])
    b = np.array([targets_mg_l[el] for el in elements], dtype=float)
    now = np.array([current_mg_l[el] for el in elements], dtype=float)
    for el, row, t, c in zip(elements, A, b, now):
        if c < t and not row.any():
            raise ValueError(f"no listed salt supplies {el}")
    x, _ = nnls(A / b[:, None], (b - now) / b)
    added = recipe_composition({s: float(g) for s, g in zip(salts, x)})
    after = {el: float(current_mg_l[el]) + added.get(el, 0.0) for el in elements}
    return Correction(
        {s: float(g) * volume_l for s, g in zip(salts, x)},
        after,
        {el: after[el] - targets_mg_l[el] for el in elements},
        {el: float(current_mg_l[el]) - targets_mg_l[el] for el in elements if current_mg_l[el] > targets_mg_l[el]},
        {el: v for el, v in added.items() if el not in targets_mg_l and v > 0},
    )
