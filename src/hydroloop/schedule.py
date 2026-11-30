"""Staggered planting schedules."""
from __future__ import annotations

import math
from dataclasses import dataclass
from datetime import date, timedelta

import pandas as pd

__all__ = ["Stagger", "stagger"]


@dataclass(frozen=True)
class Stagger:
    """cohorts : number of plantings in the ground at steady state.
    area_per_cohort_m2 : growing area given to each planting.
    harvest_per_interval_kg : harvest at each interval once steady.
    first_harvest_day : days from the first planting to the first harvest.
    calendar : one row per planting, with planting and harvest dates."""

    cohorts: int
    area_per_cohort_m2: float
    harvest_per_interval_kg: float
    first_harvest_day: int
    calendar: pd.DataFrame


def stagger(
    *,
    cycle_days: int,
    interval_days: int,
    total_area_m2: float,
    yield_kg_m2: float,
    start: date,
    horizon_days: int,
) -> Stagger:
    """Plan equal plantings every ``interval_days`` so that harvests are steady.

    The area is divided among the cohorts that occupy it at once, which is
    the cycle length divided by the interval, rounded up. Each planting is
    harvested ``cycle_days`` later and its area is replanted the same day.
    """
    if min(cycle_days, interval_days, horizon_days) <= 0 or total_area_m2 <= 0 or yield_kg_m2 < 0:
        raise ValueError("durations and area must be positive and yield non-negative")
    if interval_days > cycle_days:
        raise ValueError("interval_days cannot exceed cycle_days")
    cohorts = math.ceil(cycle_days / interval_days)
    area = total_area_m2 / cohorts
    rows = []
    for i in range(0, horizon_days // interval_days + 1):
        planted = start + timedelta(days=i * interval_days)
        harvest = planted + timedelta(days=cycle_days)
        rows.append({"planting": i + 1, "bed": i % cohorts + 1, "planted": planted, "harvested": harvest,
                     "area_m2": area, "harvest_kg": area * yield_kg_m2,
                     "within_horizon": (harvest - start).days <= horizon_days})
    return Stagger(cohorts, area, area * yield_kg_m2, cycle_days, pd.DataFrame(rows))
