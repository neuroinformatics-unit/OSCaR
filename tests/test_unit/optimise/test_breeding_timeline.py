from datetime import date, timedelta

import pytest

from oscar_colony.breeding_scheme import Genotype
from oscar_colony.optimise.breeding_timeline import (
    BreedingTimings,
    InfeasibleTimelineError,
    calculate_breeding_timeline,
)
from oscar_colony.optimise.surplus_summary import SexSplit

TODAY = date.today()


@pytest.mark.parametrize(
    "timings, target_date, available_breeding_stock, expected_pairing_date, "
    "expected_ready_date",
    [
        pytest.param(
            BreedingTimings(),
            None,
            None,
            TODAY,
            TODAY + timedelta(days=50),
            id="asap",
        ),
        pytest.param(
            BreedingTimings(),
            TODAY + timedelta(days=100),
            None,
            TODAY + timedelta(days=50),
            TODAY + timedelta(days=100),
            id="target date",
        ),
        pytest.param(
            BreedingTimings(gestation_days=5),
            None,
            None,
            TODAY,
            TODAY + timedelta(days=35),
            id="custom gestation",
        ),
        pytest.param(
            BreedingTimings(pairing_to_mating_days=3),
            None,
            None,
            TODAY,
            TODAY + timedelta(days=53),
            id="pairing delay",
        ),
        pytest.param(
            BreedingTimings(),
            None,
            {
                (Genotype.HOM,): SexSplit(10, 20),
                (Genotype.WT,): SexSplit(50, 0),
                (Genotype.HET,): SexSplit(0, 300),
            },
            TODAY,
            TODAY + timedelta(days=134),
            id="male moves",
        ),
        pytest.param(
            BreedingTimings(),
            None,
            {
                (Genotype.HOM,): SexSplit(10, 20),
                (Genotype.WT,): SexSplit(50, 0),
                (Genotype.HET,): SexSplit(0, 50),
            },
            TODAY,
            TODAY + timedelta(days=281),
            id="repeat litters",
        ),
    ],
)
def test_calculate_breeding_timeline(
    timings,
    target_date,
    available_breeding_stock,
    expected_pairing_date,
    expected_ready_date,
    n_matings_1_mutation_sexed,
):
    assert calculate_breeding_timeline(
        30,
        target_date,
        timings,
        n_matings_1_mutation_sexed,
        available_breeding_stock,
    ) == (expected_pairing_date, expected_ready_date)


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
        pytest.param(
            30,
            None,
            BreedingTimings(days_to_remate_after_birth=-1),
            ValueError,
            id="negative days to remate",
        ),
        pytest.param(
            30,
            None,
            BreedingTimings(male_moves=-1),
            ValueError,
            id="negative move interval",
        ),
        pytest.param(
            30,
            None,
            BreedingTimings(pairing_to_mating_days=-1),
            ValueError,
            id="negative pairing delay",
        ),
        pytest.param(
            30,
            None,
            BreedingTimings(max_females_per_male=0),
            ValueError,
            id="no females per male",
        ),
    ],
)
def test_calculate_breeding_timeline_invalid(
    target_age_days, target_date, timings, expected_error
):
    with pytest.raises(expected_error):
        calculate_breeding_timeline(target_age_days, target_date, timings)
