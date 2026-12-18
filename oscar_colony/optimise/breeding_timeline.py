from dataclasses import dataclass
from datetime import date, timedelta

import numpy as np

from oscar_colony.breeding_scheme import Genotype, SexedBreedingScheme
from oscar_colony.optimise.surplus_summary import SexSplit


class InfeasibleTimelineError(Exception):
    """Raised when the required timeline is infeasible."""


@dataclass
class BreedingTimings:
    gestation_days: int = 20
    pairing_to_mating_days: int = 0
    days_to_remate_after_birth: int = 1
    max_females_per_male: int = 2
    male_move_interval_days: int = 12

    @property
    def time_between_litters_days(self) -> int:
        return self.gestation_days + self.days_to_remate_after_birth


def calculate_breeding_timeline(
    target_age_days: int,
    target_date: date | None = None,
    timings: BreedingTimings = BreedingTimings(),
    n_matings_per_scheme: dict[SexedBreedingScheme, int] | None = None,
    available_breeding_stock: dict[tuple[Genotype, ...], SexSplit]
    | None = None,
) -> tuple[date, date]:
    """
    Calculate when to pair the parents so their offspring are
    target_age_days old on the target_date.

    If target_date isn't given, pairing starts asap.

    Parameters
    ----------
    target_age_days : int
        Days old the animals need to be.
    target_date : date | None, optional
        Date the animals are needed by. If None - asap.
    timings : BreedingTimings, optional
        Breeding timings to use.
    n_matings_per_scheme : dict[SexedBreedingScheme, int], optional
        Number of matings per breeding scheme. If None, or no
        available_breeding_stock, all matings happen at once.
    available_breeding_stock : dict[tuple[Genotype, ...], SexSplit], optional
        Breeders in stock per genotype. Males move to a new group of
        females every male_move_interval_days.

    Returns
    -------
    tuple[date, date]
        The date to pair the first group of parents, and the date the last
        litter reaches target_age_days.

    Raises
    ------
    ValueError
        If target_age_days or any of the timings is negative, or
        max_females_per_male is below 1.
    InfeasibleTimelineError
        If there isn't enough time between today and target_date.
    """
    if (
        min(
            target_age_days,
            timings.gestation_days,
            timings.pairing_to_mating_days,
            timings.days_to_remate_after_birth,
            timings.male_move_interval_days,
        )
        < 0
    ):
        raise ValueError("Target age and timings must be non-negative")
    if timings.max_females_per_male < 1:
        raise ValueError("Each male needs at least one female")

    # the male genotype with the most groups of females sets the deadline
    n_groups = 1
    if n_matings_per_scheme and available_breeding_stock:
        n_litters: dict[tuple[Genotype, ...], int] = {}
        for scheme, n_matings in n_matings_per_scheme.items():
            genotype = scheme.male_genotype
            n_litters[genotype] = n_litters.get(genotype, 0) + n_matings

        for genotype, n in n_litters.items():
            n_per_group = (
                timings.max_females_per_male
                * available_breeding_stock[genotype].n_males
            )
            n_groups = max(n_groups, int(np.ceil(n / n_per_group)))

    calculated_days_deadline = timedelta(
        days=(n_groups - 1) * timings.male_move_interval_days
        + timings.pairing_to_mating_days
        + timings.gestation_days
        + target_age_days
    )
    today = date.today()
    if target_date is None:
        target_date = today + calculated_days_deadline

    breeding_start_date = target_date - calculated_days_deadline
    if breeding_start_date < today:
        raise InfeasibleTimelineError(f"Can't be ready by {target_date}")

    return breeding_start_date, target_date
