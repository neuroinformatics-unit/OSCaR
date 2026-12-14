import pytest

from oscar_colony.breeding_scheme import (
    BreedingScheme,
    Genotype,
    SexedBreedingScheme,
    generate_breeding_schemes,
)


@pytest.mark.parametrize(
    "n_mutations, expected_schemes",
    [
        pytest.param(
            1,
            [
                BreedingScheme((Genotype.WT,), (Genotype.WT,)),
                BreedingScheme((Genotype.WT,), (Genotype.HOM,)),
                BreedingScheme((Genotype.WT,), (Genotype.HET,)),
                BreedingScheme((Genotype.HOM,), (Genotype.HOM,)),
                BreedingScheme((Genotype.HOM,), (Genotype.HET,)),
                BreedingScheme((Genotype.HET,), (Genotype.HET,)),
            ],
            id="one mutation",
        ),
        pytest.param(
            2,
            [
                BreedingScheme(
                    (Genotype.WT, Genotype.WT), (Genotype.WT, Genotype.WT)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.WT), (Genotype.WT, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.WT), (Genotype.WT, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.WT), (Genotype.HOM, Genotype.WT)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.WT), (Genotype.HOM, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.WT), (Genotype.HOM, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.WT), (Genotype.HET, Genotype.WT)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.WT), (Genotype.HET, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.WT), (Genotype.HET, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HOM), (Genotype.WT, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HOM), (Genotype.WT, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HOM), (Genotype.HOM, Genotype.WT)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HOM), (Genotype.HOM, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HOM), (Genotype.HOM, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HOM), (Genotype.HET, Genotype.WT)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HOM), (Genotype.HET, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HOM), (Genotype.HET, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HET), (Genotype.WT, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HET), (Genotype.HOM, Genotype.WT)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HET), (Genotype.HOM, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HET), (Genotype.HOM, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HET), (Genotype.HET, Genotype.WT)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HET), (Genotype.HET, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.WT, Genotype.HET), (Genotype.HET, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.WT), (Genotype.HOM, Genotype.WT)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.WT), (Genotype.HOM, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.WT), (Genotype.HOM, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.WT), (Genotype.HET, Genotype.WT)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.WT), (Genotype.HET, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.WT), (Genotype.HET, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.HOM), (Genotype.HOM, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.HOM), (Genotype.HOM, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.HOM), (Genotype.HET, Genotype.WT)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.HOM), (Genotype.HET, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.HOM), (Genotype.HET, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.HET), (Genotype.HOM, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.HET), (Genotype.HET, Genotype.WT)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.HET), (Genotype.HET, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.HOM, Genotype.HET), (Genotype.HET, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.HET, Genotype.WT), (Genotype.HET, Genotype.WT)
                ),
                BreedingScheme(
                    (Genotype.HET, Genotype.WT), (Genotype.HET, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.HET, Genotype.WT), (Genotype.HET, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.HET, Genotype.HOM), (Genotype.HET, Genotype.HOM)
                ),
                BreedingScheme(
                    (Genotype.HET, Genotype.HOM), (Genotype.HET, Genotype.HET)
                ),
                BreedingScheme(
                    (Genotype.HET, Genotype.HET), (Genotype.HET, Genotype.HET)
                ),
            ],
            id="two mutations",
        ),
    ],
)
def test_generate_breeding_schemes(n_mutations, expected_schemes):
    schemes = generate_breeding_schemes(n_mutations)
    assert schemes == expected_schemes


@pytest.mark.parametrize(
    "parent_1_genotype, parent_2_genotype, expected_ratios",
    [
        pytest.param(
            (Genotype.WT,),
            (Genotype.WT,),
            {(Genotype.WT,): 1},
            id="WT x WT",
        ),
        pytest.param(
            (Genotype.WT,),
            (Genotype.HET,),
            {(Genotype.WT,): 0.5, (Genotype.HET,): 0.5},
            id="WT x HET",
        ),
        pytest.param(
            (Genotype.WT,),
            (Genotype.HOM,),
            {(Genotype.HET,): 1},
            id="WT x HOM",
        ),
        pytest.param(
            (Genotype.HET,),
            (Genotype.HOM,),
            {(Genotype.HOM,): 0.5, (Genotype.HET,): 0.5},
            id="HET x HOM",
        ),
        pytest.param(
            (Genotype.HOM,),
            (Genotype.HOM,),
            {
                (Genotype.HOM,): 1,
            },
            id="HOM x HOM",
        ),
        pytest.param(
            (Genotype.HET,),
            (Genotype.HET,),
            {
                (Genotype.WT,): 0.25,
                (Genotype.HET,): 0.5,
                (Genotype.HOM,): 0.25,
            },
            id="HET x HET",
        ),
    ],
)
def test_mendelian_ratio_single_mutation(
    parent_1_genotype, parent_2_genotype, expected_ratios
):
    scheme = BreedingScheme(
        parent_1_genotype=parent_1_genotype,
        parent_2_genotype=parent_2_genotype,
    )
    assert scheme.mendelian_ratio() == expected_ratios


@pytest.mark.parametrize(
    "parent_1_genotype, parent_2_genotype, expected_ratios",
    [
        pytest.param(
            (Genotype.WT, Genotype.HET),
            (Genotype.HET, Genotype.HOM),
            {
                (Genotype.WT, Genotype.HET): 0.25,
                (Genotype.WT, Genotype.HOM): 0.25,
                (Genotype.HET, Genotype.HET): 0.25,
                (Genotype.HET, Genotype.HOM): 0.25,
            },
            id="WT,HET x HET,HOM",
        ),
        pytest.param(
            (Genotype.HET, Genotype.HET),
            (Genotype.HET, Genotype.HET),
            {
                (Genotype.WT, Genotype.WT): 0.0625,
                (Genotype.WT, Genotype.HET): 0.125,
                (Genotype.WT, Genotype.HOM): 0.0625,
                (Genotype.HET, Genotype.WT): 0.125,
                (Genotype.HET, Genotype.HET): 0.25,
                (Genotype.HET, Genotype.HOM): 0.125,
                (Genotype.HOM, Genotype.WT): 0.0625,
                (Genotype.HOM, Genotype.HET): 0.125,
                (Genotype.HOM, Genotype.HOM): 0.0625,
            },
            id="HET,HET x HET,HET",
        ),
        pytest.param(
            (Genotype.HET, Genotype.HOM),
            (Genotype.HOM, Genotype.HET),
            {
                (Genotype.HET, Genotype.HET): 0.25,
                (Genotype.HET, Genotype.HOM): 0.25,
                (Genotype.HOM, Genotype.HET): 0.25,
                (Genotype.HOM, Genotype.HOM): 0.25,
            },
            id="HET,HOM x HOM,HET",
        ),
        pytest.param(
            (Genotype.HET, Genotype.HET),
            (Genotype.HET, Genotype.WT),
            {
                (Genotype.WT, Genotype.WT): 0.125,
                (Genotype.WT, Genotype.HET): 0.125,
                (Genotype.HET, Genotype.WT): 0.25,
                (Genotype.HET, Genotype.HET): 0.25,
                (Genotype.HOM, Genotype.WT): 0.125,
                (Genotype.HOM, Genotype.HET): 0.125,
            },
            id="HET,HET x HET,WT",
        ),
    ],
)
def test_mendelian_ratio_two_mutations(
    parent_1_genotype, parent_2_genotype, expected_ratios
):
    scheme = BreedingScheme(
        parent_1_genotype=parent_1_genotype,
        parent_2_genotype=parent_2_genotype,
    )
    assert scheme.mendelian_ratio() == expected_ratios


@pytest.mark.parametrize(
    "parent_1_genotype, parent_2_genotype, expected_ratios",
    [
        pytest.param(
            (Genotype.WT, Genotype.HET, Genotype.WT),
            (Genotype.HET, Genotype.HET, Genotype.HET),
            {
                (Genotype.WT, Genotype.WT, Genotype.WT): 0.0625,
                (Genotype.WT, Genotype.WT, Genotype.HET): 0.0625,
                (Genotype.WT, Genotype.HET, Genotype.WT): 0.125,
                (Genotype.WT, Genotype.HET, Genotype.HET): 0.125,
                (Genotype.WT, Genotype.HOM, Genotype.WT): 0.0625,
                (Genotype.WT, Genotype.HOM, Genotype.HET): 0.0625,
                (Genotype.HET, Genotype.WT, Genotype.WT): 0.0625,
                (Genotype.HET, Genotype.WT, Genotype.HET): 0.0625,
                (Genotype.HET, Genotype.HET, Genotype.WT): 0.125,
                (Genotype.HET, Genotype.HET, Genotype.HET): 0.125,
                (Genotype.HET, Genotype.HOM, Genotype.WT): 0.0625,
                (Genotype.HET, Genotype.HOM, Genotype.HET): 0.0625,
            },
            id="WT,HET,WT x HET,HET,HET",
        ),
        pytest.param(
            (Genotype.HET, Genotype.HET, Genotype.HET),
            (Genotype.HET, Genotype.HET, Genotype.HET),
            {
                (Genotype.WT, Genotype.WT, Genotype.WT): 0.015625,
                (Genotype.WT, Genotype.WT, Genotype.HET): 0.03125,
                (Genotype.WT, Genotype.WT, Genotype.HOM): 0.015625,
                (Genotype.WT, Genotype.HET, Genotype.WT): 0.03125,
                (Genotype.WT, Genotype.HET, Genotype.HET): 0.0625,
                (Genotype.WT, Genotype.HET, Genotype.HOM): 0.03125,
                (Genotype.WT, Genotype.HOM, Genotype.WT): 0.015625,
                (Genotype.WT, Genotype.HOM, Genotype.HET): 0.03125,
                (Genotype.WT, Genotype.HOM, Genotype.HOM): 0.015625,
                (Genotype.HET, Genotype.WT, Genotype.WT): 0.03125,
                (Genotype.HET, Genotype.WT, Genotype.HET): 0.0625,
                (Genotype.HET, Genotype.WT, Genotype.HOM): 0.03125,
                (Genotype.HET, Genotype.HET, Genotype.WT): 0.0625,
                (Genotype.HET, Genotype.HET, Genotype.HET): 0.125,
                (Genotype.HET, Genotype.HET, Genotype.HOM): 0.0625,
                (Genotype.HET, Genotype.HOM, Genotype.WT): 0.03125,
                (Genotype.HET, Genotype.HOM, Genotype.HET): 0.0625,
                (Genotype.HET, Genotype.HOM, Genotype.HOM): 0.03125,
                (Genotype.HOM, Genotype.WT, Genotype.WT): 0.015625,
                (Genotype.HOM, Genotype.WT, Genotype.HET): 0.03125,
                (Genotype.HOM, Genotype.WT, Genotype.HOM): 0.015625,
                (Genotype.HOM, Genotype.HET, Genotype.WT): 0.03125,
                (Genotype.HOM, Genotype.HET, Genotype.HET): 0.0625,
                (Genotype.HOM, Genotype.HET, Genotype.HOM): 0.03125,
                (Genotype.HOM, Genotype.HOM, Genotype.WT): 0.015625,
                (Genotype.HOM, Genotype.HOM, Genotype.HET): 0.03125,
                (Genotype.HOM, Genotype.HOM, Genotype.HOM): 0.015625,
            },
            id="HET,HET,HET x HET,HET,HET",
        ),
    ],
)
def test_mendelian_ratio_three_mutations(
    parent_1_genotype, parent_2_genotype, expected_ratios
):
    scheme = BreedingScheme(
        parent_1_genotype=parent_1_genotype,
        parent_2_genotype=parent_2_genotype,
    )
    assert scheme.mendelian_ratio() == expected_ratios


def test_breeding_scheme_equality():
    """
    Check breeding schemes are marked as equal independent of parent 1 vs
    2 order.
    """
    parent_1_genotype = (Genotype.WT, Genotype.HET)
    parent_2_genotype = (Genotype.HOM, Genotype.HOM)

    assert BreedingScheme(
        parent_1_genotype, parent_2_genotype
    ) == BreedingScheme(parent_1_genotype, parent_2_genotype)
    assert BreedingScheme(
        parent_1_genotype, parent_2_genotype
    ) == BreedingScheme(parent_2_genotype, parent_1_genotype)
    assert BreedingScheme(
        parent_1_genotype, parent_2_genotype
    ) != BreedingScheme(parent_2_genotype, parent_2_genotype)


@pytest.mark.parametrize(
    "male, female, expected_string",
    [
        pytest.param(
            (Genotype.HET,),
            (Genotype.HOM,),
            "male het x female hom",
            id="1 mutation",
        ),
        pytest.param(
            (Genotype.WT, Genotype.HET),
            (Genotype.HOM, Genotype.HOM),
            "male wt_het x female hom_hom",
            id="2 mutations",
        ),
    ],
)
def test_sexed_breeding_scheme(male, female, expected_string):
    """Check SexedBreedingScheme tracks the sex of each genotype pair,
    providing the same BreedingScheme either way round."""
    sexed_breeding_scheme = SexedBreedingScheme(male, female)
    swapped = SexedBreedingScheme(female, male)

    assert repr(sexed_breeding_scheme) == expected_string
    assert sexed_breeding_scheme == SexedBreedingScheme(male, female)
    assert sexed_breeding_scheme != swapped
    assert sexed_breeding_scheme.breeding_scheme() == swapped.breeding_scheme()


@pytest.mark.parametrize("scheme_class", [BreedingScheme, SexedBreedingScheme])
def test_mismatched_genotype_lengths(scheme_class):
    """Check BreedingScheme and SexedBreedingScheme refuse parent genotypes
    with a different number of mutations."""
    with pytest.raises(ValueError, match="same length"):
        scheme_class((Genotype.WT,), (Genotype.HET, Genotype.HOM))


@pytest.mark.parametrize(
    "genotype_string, genotype_tuple",
    [
        pytest.param("wt", (Genotype.WT,), id="WT"),
        pytest.param("wt_het", (Genotype.WT, Genotype.HET), id="WT_HET"),
        pytest.param(
            "wt_het_hom",
            (Genotype.WT, Genotype.HET, Genotype.HOM),
            id="WT_HET_HOM",
        ),
    ],
)
@pytest.mark.parametrize("conversion_direction", ["from", "to"])
def test_genotype_conversion(
    genotype_string, genotype_tuple, conversion_direction
):
    """Test conversion of a tuple of genotypes to / from a string"""

    if conversion_direction == "from":
        assert Genotype.from_string(genotype_string) == genotype_tuple
    else:
        assert Genotype.to_string(genotype_tuple) == genotype_string
