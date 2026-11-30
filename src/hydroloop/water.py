"""Water balance for a growing system."""
from __future__ import annotations

from dataclasses import dataclass

__all__ = ["WaterBalance", "water_balance"]


@dataclass(frozen=True)
class WaterBalance:
    """Volumes in litres over the accounting period."""

    makeup_l: float
    harvest_water_l: float
    discharged_l: float
    storage_change_l: float
    unaccounted_l: float
    transpired_l: float | None
    condensate_recovered_l: float | None
    recovery_fraction: float | None
    water_per_kg_fresh: float | None


def water_balance(
    *,
    makeup_l: float,
    fresh_harvest_kg: float,
    harvest_water_fraction: float,
    discharged_l: float = 0.0,
    storage_change_l: float = 0.0,
    transpired_l: float | None = None,
    condensate_recovered_l: float | None = None,
) -> WaterBalance:
    """Close the water balance over a period.

    makeup_l : water added from outside the system.
    harvest_water_fraction : water share of the fresh harvest, from drying.
    discharged_l : solution drained to waste.
    storage_change_l : change in stored water (positive when tanks end fuller).
    transpired_l, condensate_recovered_l : optional, for the recovery fraction.

    ``unaccounted_l`` is makeup minus harvest water, discharge, and storage
    change. It is the water that left as vapor or by leaks and was not
    recovered. One litre of water is taken as one kilogram.
    """
    if min(makeup_l, fresh_harvest_kg, discharged_l) < 0 or not 0 <= harvest_water_fraction <= 1:
        raise ValueError("volumes must be non-negative and the water fraction between 0 and 1")
    harvest_water = fresh_harvest_kg * harvest_water_fraction
    unaccounted = makeup_l - harvest_water - discharged_l - storage_change_l
    recovery = None
    if transpired_l is not None and condensate_recovered_l is not None:
        if transpired_l <= 0 or condensate_recovered_l < 0 or condensate_recovered_l > transpired_l:
            raise ValueError("condensate recovered must lie between 0 and the transpired volume")
        recovery = condensate_recovered_l / transpired_l
    return WaterBalance(makeup_l, harvest_water, discharged_l, storage_change_l, unaccounted, transpired_l,
                        condensate_recovered_l, recovery, makeup_l / fresh_harvest_kg if fresh_harvest_kg else None)
