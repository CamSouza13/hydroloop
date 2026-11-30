"""Light, electrical energy, and expected biomass."""
from __future__ import annotations

from dataclasses import dataclass

__all__ = ["daily_light_integral", "LightBudget", "light_budget"]


def daily_light_integral(ppfd_umol_m2_s: float, photoperiod_h: float) -> float:
    """Daily light integral in mol of photons per m2 per day."""
    if ppfd_umol_m2_s < 0 or not 0 <= photoperiod_h <= 24:
        raise ValueError("ppfd must be non-negative and photoperiod between 0 and 24 hours")
    return ppfd_umol_m2_s * photoperiod_h * 3600.0 / 1e6


@dataclass(frozen=True)
class LightBudget:
    dli_mol_m2_day: float
    energy_kwh_m2_day: float
    biomass_g_m2_day: float
    biomass_g_per_kwh: float


def light_budget(
    *,
    ppfd_umol_m2_s: float,
    photoperiod_h: float,
    lamp_efficacy_umol_per_j: float,
    rue_g_per_mol: float,
    absorbed_fraction: float = 1.0,
    delivery_efficiency: float = 1.0,
) -> LightBudget:
    """Electrical energy and expected dry biomass per unit growing area.

    lamp_efficacy_umol_per_j : photons emitted per joule of electricity.
    rue_g_per_mol : radiation use efficiency, dry biomass per mole of photons.
        State whether the value is per incident or per absorbed photon and set
        ``absorbed_fraction`` to match.
    delivery_efficiency : share of emitted photons that reach the canopy.
    """
    if lamp_efficacy_umol_per_j <= 0 or rue_g_per_mol < 0:
        raise ValueError("efficacy must be positive and RUE non-negative")
    for name, v in (("absorbed_fraction", absorbed_fraction), ("delivery_efficiency", delivery_efficiency)):
        if not 0 < v <= 1:
            raise ValueError(f"{name} must be in (0, 1]")
    dli = daily_light_integral(ppfd_umol_m2_s, photoperiod_h)
    joules = dli * 1e6 / (lamp_efficacy_umol_per_j * delivery_efficiency)
    kwh = joules / 3.6e6
    biomass = dli * absorbed_fraction * rue_g_per_mol
    return LightBudget(dli, kwh, biomass, biomass / kwh if kwh else 0.0)
