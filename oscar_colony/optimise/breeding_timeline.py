from dataclasses import dataclass
from datetime import date, timedelta


class InfeasibleTimelineError(Exception):
    """Raised when the required timeline is infeasible."""


@dataclass
class BreedingTimings:
    gestation_days: int = 20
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

    Returns
    -------
    tuple[date, date]
        The date to pair the parents, and the date the animals reach
        target_age_days.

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
            timings.days_to_remate_after_birth,
            timings.male_move_interval_days,
        )
        < 0
    ):
        raise ValueError("Target age and timings must be non-negative")
    if timings.max_females_per_male < 1:
        raise ValueError("Each male needs at least one female")

    calculated_days_deadline = timedelta(
        days=timings.gestation_days + target_age_days
    )
    today = date.today()
    if target_date is None:
        target_date = today + calculated_days_deadline

    breeding_start_date = target_date - calculated_days_deadline
    if breeding_start_date < today:
        raise InfeasibleTimelineError(f"Can't be ready by {target_date}")

    return breeding_start_date, target_date
