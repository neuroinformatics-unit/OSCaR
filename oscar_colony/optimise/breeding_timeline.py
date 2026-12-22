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
    male_moves: int = 12
    breeder_age_days: int = 42
    max_breeding_age_days: int = 84

    @property
    def days_between_litters(self) -> int:
        return self.gestation_days + self.days_to_remate_after_birth

    @property
    def max_matings_per_male(self) -> int:
        breeding_days = self.max_breeding_age_days - self.breeder_age_days
        n_sessions = breeding_days // max(1, self.male_moves) + 1
        return self.max_females_per_male * n_sessions

    @property
    def max_litters_per_female(self) -> int:
        breeding_days = self.max_breeding_age_days - self.breeder_age_days
        return breeding_days // max(1, self.days_between_litters) + 1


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
        Breeders in stock per genotype. Males move to a new group of females
        every male_moves, and females have another litter every
        days_between_litters.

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
            timings.male_moves,
        )
        < 0
    ):
        raise ValueError("Target age and timings must be non-negative")
    if timings.max_females_per_male < 1:
        raise ValueError("Each male needs at least one female")

    delay_days = 0
    if n_matings_per_scheme and available_breeding_stock:
        delay_days = _calculate_delay_days(
            n_matings_per_scheme, available_breeding_stock, timings
        )

    calculated_days_deadline = timedelta(
        days=delay_days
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


def _calculate_delay_days(
    n_matings_per_scheme: dict[SexedBreedingScheme, int],
    available_breeding_stock: dict[tuple[Genotype, ...], SexSplit],
    timings: BreedingTimings,
) -> int:
    """
    Calculate the days until the last session of matings can start.

    Parameters
    ----------
    n_matings_per_scheme : dict[SexedBreedingScheme, int]
        Number of matings per breeding scheme.
    available_breeding_stock : dict[tuple[Genotype, ...], SexSplit]
        Breeders in stock per genotype.
    timings : BreedingTimings
        Breeding timings to use.

    Returns
    -------
    int
        Days from the first session to the last, for the slowest parent
        genotype.
    """
    n_litters: dict[tuple[tuple[Genotype, ...], str], int] = {}
    for scheme, n_matings in n_matings_per_scheme.items():
        for parent in [
            (scheme.male_genotype, "m"),
            (scheme.female_genotype, "f"),
        ]:
            n_litters[parent] = n_litters.get(parent, 0) + n_matings

    delay_days = 0
    for (genotype, sex), n in n_litters.items():
        stock = available_breeding_stock[genotype]
        if sex == "m":
            n_per_session = timings.max_females_per_male * stock.n_males
            interval = timings.male_moves
        else:
            n_per_session = stock.n_females
            interval = timings.days_between_litters
        n_sessions = int(np.ceil(n / n_per_session))
        delay_days = max(delay_days, (n_sessions - 1) * interval)

    return delay_days
