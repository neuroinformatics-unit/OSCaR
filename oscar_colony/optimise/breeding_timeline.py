from dataclasses import dataclass
from datetime import date, timedelta

from oscar_colony.breeding_scheme import (
    BreedingScheme,
    Genotype,
    SexedBreedingScheme,
)
from oscar_colony.optimise.surplus_summary import SexSplit


class InfeasibleTimelineError(Exception):
    """Raised when the required timeline is infeasible."""


@dataclass
class BreedingTimings:
    gestation_days: int = 20
    max_females_per_male: int = 2


def calculate_breeding_timeline(
    target_age_days: int,
    target_date: date | None = None,
    timings: BreedingTimings = BreedingTimings(),
    n_matings_per_scheme: dict[BreedingScheme | SexedBreedingScheme, int]
    | None = None,
    available_breeding_stock: dict[tuple[Genotype, ...], SexSplit]
    | None = None,
) -> tuple[date, date]:
    """
    Calculate when to pair the parents so their offspring are
    target_age_days old on the target_date.

    If target_date isn't given, pairing starts asap.

    When n_matings_per_scheme and available_breeding_stock are given, each
    male mates with up to x females at a time. Each session adds a single extra
    gestation period to the timeline.

    Parameters
    ----------
    target_age_days : int
        Days old the animals need to be.
    target_date : date | None, optional
        Date the animals are needed by. If None - asap.
    timings : BreedingTimings, optional
        Breeding timings to use.
    n_matings_per_scheme : dict[SexedBreedingScheme, int], optional
        Number of matings per breeding scheme, from
        calculate_optimal_scheme. If None, all matings happen at once.
    available_breeding_stock : dict[tuple[Genotype, ...], SexSplit], optional
        Breeders in stock per genotype, as a SexSplit of (n_males,
        n_females). If None, all matings happen at once.

    Returns
    -------
    tuple[date, date]
        The date to pair the parents, and the date the animals reach
        target_age_days.

    Raises
    ------
    ValueError
        If target_age_days or gestation_days is negative.
    InfeasibleTimelineError
        If there isn't enough time between today and target_date.
    """
    if target_age_days < 0 or timings.gestation_days < 0:
        raise ValueError(
            "Target age and gestation duration must be non-negative"
        )

    n_sessions = 1
    if (
        n_matings_per_scheme is not None
        and available_breeding_stock is not None
    ):
        n_litters_per_male: dict[tuple[Genotype, ...], int] = {}
        for scheme, n_matings in n_matings_per_scheme.items():
            assert isinstance(scheme, SexedBreedingScheme)
            n_litters_per_male[scheme.male_genotype] = (
                n_litters_per_male.get(scheme.male_genotype, 0) + n_matings
            )

        for male, n_litters in n_litters_per_male.items():
            litters_per_session = (
                timings.max_females_per_male
                * available_breeding_stock[male].n_males
            )
            breeding_sessions = n_litters // litters_per_session

            if n_litters % litters_per_session:
                breeding_sessions += 1
            n_sessions = max(n_sessions, breeding_sessions)

    calculated_days_deadline = timedelta(
        days=n_sessions * timings.gestation_days + target_age_days
    )
    today = date.today()
    if target_date is None:
        target_date = today + calculated_days_deadline

    breeding_start_date = target_date - calculated_days_deadline
    if breeding_start_date < today:
        raise InfeasibleTimelineError(f"Can't be ready by {target_date}")

    return breeding_start_date, target_date
