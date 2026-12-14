from datetime import date, timedelta

import pytest

from oscar_colony.breeding_scheme import Genotype, SexedBreedingScheme
from oscar_colony.optimise.breeding_timeline import (
    BreedingTimings,
    InfeasibleTimelineError,
    calculate_breeding_timeline,
)
from oscar_colony.optimise.surplus_summary import SexSplit

TODAY = date.today()


@pytest.mark.parametrize(
    "timings, target_date, expected_pairing_date, expected_ready_date",
    [
        pytest.param(
            BreedingTimings(),
            None,
            TODAY,
            TODAY + timedelta(days=50),
            id="asap",
        ),
        pytest.param(
            BreedingTimings(),
            TODAY + timedelta(days=100),
            TODAY + timedelta(days=50),
            TODAY + timedelta(days=100),
            id="target date",
        ),
        pytest.param(
            BreedingTimings(gestation_days=5),
            None,
            TODAY,
            TODAY + timedelta(days=35),
            id="custom gestation",
        ),
    ],
)
def test_calculate_breeding_timeline(
    timings, target_date, expected_pairing_date, expected_ready_date
):
    assert calculate_breeding_timeline(30, target_date, timings) == (
        expected_pairing_date,
        expected_ready_date,
    )


@pytest.mark.parametrize(
    "n_matings_per_scheme, available_breeding_stock, timings, expected_n_days",
    [
        pytest.param(
            {SexedBreedingScheme((Genotype.HOM,), (Genotype.HET,)): 10},
            {
                (Genotype.HET,): SexSplit(0, 10),
                (Genotype.HOM,): SexSplit(1, 0),
            },
            BreedingTimings(),
            130,
            id="1 male, 10 litters - 5 sessions",
        ),
        pytest.param(
            {SexedBreedingScheme((Genotype.HOM,), (Genotype.HET,)): 9},
            {
                (Genotype.HET,): SexSplit(0, 10),
                (Genotype.HOM,): SexSplit(1, 0),
            },
            BreedingTimings(),
            130,
            id="1 male, 9 litters - 5 sessions",
        ),
        pytest.param(
            {SexedBreedingScheme((Genotype.HOM,), (Genotype.HET,)): 4},
            {
                (Genotype.HET,): SexSplit(0, 10),
                (Genotype.HOM,): SexSplit(1, 0),
            },
            BreedingTimings(max_females_per_male=1),
            110,
            id="1 male, 4 litters, pairs - 4 sessions",
        ),
        pytest.param(
            {SexedBreedingScheme((Genotype.HOM,), (Genotype.HET,)): 5},
            {
                (Genotype.HET,): SexSplit(0, 10),
                (Genotype.HOM,): SexSplit(3, 0),
            },
            BreedingTimings(),
            50,
            id="3 males, 5 litters - 1 session",
        ),
        pytest.param(
            {
                SexedBreedingScheme((Genotype.HOM,), (Genotype.HET,)): 4,
                SexedBreedingScheme((Genotype.HOM,), (Genotype.HOM,)): 2,
                SexedBreedingScheme((Genotype.HET,), (Genotype.HET,)): 3,
            },
            {
                (Genotype.HET,): SexSplit(1, 10),
                (Genotype.HOM,): SexSplit(1, 2),
            },
            BreedingTimings(),
            90,
            id="hom 3 sessions, het 2 sessions - 3 sessions",
        ),
    ],
)
def test_calculate_breeding_timeline_stock(
    n_matings_per_scheme, available_breeding_stock, timings, expected_n_days
):
    assert calculate_breeding_timeline(
        30,
        timings=timings,
        n_matings_per_scheme=n_matings_per_scheme,
        available_breeding_stock=available_breeding_stock,
    ) == (TODAY, TODAY + timedelta(days=expected_n_days))


@pytest.mark.parametrize(
    "target_age_days, target_date, timings, expected_error",
    [
        pytest.param(
            30,
            TODAY + timedelta(days=49),
            BreedingTimings(),
            InfeasibleTimelineError,
            id="too soon",
        ),
        pytest.param(
            -10, None, BreedingTimings(), ValueError, id="negative age"
        ),
        pytest.param(
            30,
            None,
            BreedingTimings(gestation_days=-10),
            ValueError,
            id="negative gestation",
        ),
    ],
)
def test_calculate_breeding_timeline_invalid(
    target_age_days, target_date, timings, expected_error
):
    with pytest.raises(expected_error):
        calculate_breeding_timeline(target_age_days, target_date, timings)
