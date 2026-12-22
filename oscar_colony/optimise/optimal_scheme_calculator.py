from collections.abc import Sequence

import numpy as np
from scipy.optimize import LinearConstraint, milp

from oscar_colony.breeding_scheme import (
    BreedingScheme,
    Genotype,
    SexedBreedingScheme,
)
from oscar_colony.historical_stats import LineStatistics
from oscar_colony.optimise.breeding_timeline import BreedingTimings
from oscar_colony.optimise.estimate_offspring import (
    ExpectedOffspring,
    estimate_n_offspring_per_mating,
)
from oscar_colony.optimise.surplus_summary import (
    SexSplit,
    SurplusSummary,
    create_surplus_summary,
)


def calculate_optimal_scheme(
    required_n_per_genotype: dict[tuple[Genotype, ...], int | SexSplit],
    line_stats: LineStatistics,
    default_litter_size: int,
    min_n_matings: int = 3,
    min_n_genotyped_offspring: int = 10,
    min_n_sexed_offspring: int = 30,
    available_breeding_stock: dict[tuple[Genotype, ...], SexSplit]
    | None = None,
    timings: BreedingTimings = BreedingTimings(),
) -> tuple[dict[BreedingScheme | SexedBreedingScheme, int], SurplusSummary]:
    """Calculate the optimal combination of breeding schemes to produce
    the required_n_per_genotype.

    Parameters
    ----------
    required_n_per_genotype : dict[tuple[Genotype, ...], int | SexSplit]
        Required number of individuals per genotype. Each value is either an
        int (where male / female isn't requested), or a SexSplit of
        (n_males, n_females).
    line_stats : LineStatistics
        Statistics from historical data for the line
    default_litter_size: int
        The default value used for average litter size if there isn't enough
        historical data for the line. This should usually be set to the average
        litter size across all available data for all lines.
    min_n_matings : int, optional
        Minimum number of successful matings required to use the measured
        litter size from line_stats. If there aren't enough matings for a
        specific breeding scheme, the average of the whole line will be used
        instead. If the whole line also doesn't have enough matings, then
        default_litter_size is used.
    min_n_genotyped_offspring: int, optional
        Minimum number of genotyped offspring a breeding scheme needs before
        its measured genotype proportions are used. Otherwise, the mendelian
        ratio is used.
    min_n_sexed_offspring: int, optional
        Minimum number of sexed offspring a breeding scheme needs before its
        measured proportion of males is used. Otherwise, the whole line's
        proportion is used, or 0.5 if the line doesn't have enough either.
    available_breeding_stock : dict[tuple[Genotype, ...], SexSplit], optional
        Breeders in stock per genotype, as a SexSplit of (n_males,
        n_females). If None, assumed infinite breeding stock.
    timings : BreedingTimings, optional
        Breeding timings, used to limit how many times each breeder in stock
        can mate before reaching max_breeding_age_days.

    Returns
    -------
    tuple[dict[BreedingScheme | SexedBreedingScheme, int], SurplusSummary]
        Returns 2 items:
            - optimal number of matings per breeding scheme.
              SexedBreedingScheme is used when available_breeding_stock is
              given.
            - a summary of the surplus numbers for this optimal scheme
              combination
    """

    offspring_per_scheme = estimate_n_offspring_per_mating(
        line_stats,
        default_litter_size=default_litter_size,
        min_n_genotyped_offspring=min_n_genotyped_offspring,
        min_n_sexed_offspring=min_n_sexed_offspring,
        min_n_matings=min_n_matings,
    )

    n_matings_per_scheme = _optimise_n_matings(
        required_n_per_genotype,
        offspring_per_scheme,
        available_breeding_stock,
        timings,
    )

    surplus_summary = create_surplus_summary(
        required_n_per_genotype, n_matings_per_scheme, offspring_per_scheme
    )

    return n_matings_per_scheme, surplus_summary


def _optimise_n_matings(
    required_n_per_genotype: dict[tuple[Genotype, ...], int | SexSplit],
    offspring_per_scheme: dict[BreedingScheme, ExpectedOffspring],
    available_breeding_stock: dict[tuple[Genotype, ...], SexSplit]
    | None = None,
    timings: BreedingTimings = BreedingTimings(),
) -> dict[BreedingScheme | SexedBreedingScheme, int]:
    """Calculate the optimal number of matings of each breeding scheme to
    meet the required_genotypes.

    This is framed as a linear programming (optimisation) problem with three
    parts: the decision variables (the number of matings for each breeding
    scheme, or SexedBreedingScheme when available_breeding_stock is given),
    the objective function (the surplus to minimise) and the constraints
    (that the final result must meet the given required_genotypes and -
    optionally - the given stock).

    The objective function is:
    total_surplus =
      sum(litter_size_per_scheme * n_matings_per_scheme) - total_n_required

    There is one constraint per required offspring genotype / sex combination.
    For example, if the required number of animals for a specific genotype
    is given as an integer (i.e. the user doesn't care if they are male or
    female), this creates one constraint of form:
    sum(n_of_genotype_offspring_per_mating * n_matings_per_scheme)
      >= required_n_for_genotype

    If the required number is given as a SexSplit of (n_males, n_females),
    then there will be two constraints for this genotype of form:
    sum(n_of_genotype_offspring_per_mating * proportion_male *
    n_matings_per_scheme) >= required_n_males_for_genotype

    sum(n_of_genotype_offspring_per_mating * proportion_female *
    n_matings_per_scheme) >= required_n_females_for_genotype

    If available_breeding_stock is given, there are also two constraints per
    genotype in stock, so that breeders never mate more times than they can
    before reaching max_breeding_age_days. These are of form:
    sum(n_matings_per_scheme using a male of genotype)
      <= n_males_in_stock_for_genotype * max_matings_per_male

    sum(n_matings_per_scheme using a female of genotype)
      <= n_females_in_stock_for_genotype * max_litters_per_female

    With stock, this is solved with each breeder mating once, then twice, and
    so on. The first solution with the lowest surplus is used, so breeders are
    only reused when it helps.

    Note: the solution given isn't guaranteed to be unique. There may be
    multiple combinations of different breeding schemes that result in the
    same total surplus.

    Parameters
    ----------
    required_n_per_genotype : dict[tuple[Genotype, ...], int | SexSplit]
        The required number of individuals per genotype. Each value is
        either an int (where male / female doesn't matter), or a SexSplit of
        (n_males, n_females).
    offspring_per_scheme : dict[BreedingScheme, ExpectedOffspring]
        The estimated number of offspring produced per mating of each
        breeding scheme
    available_breeding_stock : dict[tuple[Genotype, ...], SexSplit], optional
        Breeders in stock per genotype, as a SexSplit of (n_males,
        n_females). Each mating uses one male and one female. If None,
        assumed infinite breeding stock.
    timings : BreedingTimings, optional
        Breeding timings, used to limit how many times each breeder in stock
        can mate before reaching max_breeding_age_days.

    Returns
    -------
    dict[BreedingScheme | SexedBreedingScheme, int]
        Returns a dict mapping each breeding scheme to the optimal
        number of matings. SexedBreedingScheme is used when
        available_breeding_stock is given.

    Raises
    ------
    ValueError
        If the optimisation problem was infeasible, and couldn't be
        optimised or a required number isn't an int or (n_males, n_females).
        When available_breeding_stock is given, also if no breeding scheme
        can be set up from the stock, a required genotype can't be bred from
        it, or there aren't enough breeders to produce the required animals.
    """

    # Extract sorted names of breeding schemes / required genotypes as a list,
    # to ensure we always iterate through them in the same order.
    # This makes sure the same input always gives the same output. As
    # there may be multiple optimal solutions, slight changes in input order
    # can result in a different solution being returned.
    required_genotypes = sorted(list(required_n_per_genotype.keys()))

    # Without stock, any breeding scheme can be used. Since stock is finite
    # when specified, SexedBreedingScheme is used instead to specify which
    # parent genotype is male and which is female
    breeding_schemes: Sequence[BreedingScheme | SexedBreedingScheme]
    if available_breeding_stock is None:
        breeding_schemes = sorted(list(offspring_per_scheme.keys()), key=str)
    else:
        breeding_schemes = _get_sexed_breeding_schemes_from_stock(
            available_breeding_stock,
            required_n_per_genotype,
            offspring_per_scheme,
        )

    # Coefficients of the objective function we want to minimise. This will
    # be a list with length == number of breeding schemes, containing the
    # expected litter size for each. (see docstring for description of
    # objective function. We can ignore the constant, total_n_required, as
    # it won't affect the position of the solutions)
    objective_coefficients = []

    # Coefficients and constants of our constraints (see docstring for
    # description - coefficients come from the left side of the equation,
    # constants from the right).
    # Both will be a list with length == number of required sex / genotype
    # combinations - so, one item per genotype that used an int value (no sex
    # specified), and two items per genotype that used a SexSplit of
    # (n_males, n_females).
    # With each item being:
    # - For constraint_coefficients, a list of the expected number of offspring
    #   of that genotype (and sex if specified) per mating for all breeding
    #   schemes
    # - For constraint_lower_limits, the required number of individuals of that
    #   genotype (and sex if specified)

    constraint_coefficients: list[list[float]] = []
    constraint_lower_limits = []
    constraint_genotypes: list[tuple[tuple[Genotype, ...], str | None]] = []

    for genotype in required_genotypes:
        required_n = required_n_per_genotype[genotype]
        if isinstance(required_n, SexSplit):
            constraint_coefficients += [[], []]
            constraint_lower_limits += [
                required_n.n_males,
                required_n.n_females,
            ]
            constraint_genotypes += [(genotype, "m"), (genotype, "f")]
        elif isinstance(required_n, int):
            constraint_coefficients.append([])
            constraint_lower_limits.append(required_n)
            constraint_genotypes.append((genotype, None))
        else:
            raise ValueError(
                f"Required number for {Genotype.to_string(genotype)} must be "
                "an int, or a SexSplit of (n_males, n_females)"
            )

    for breeding_scheme in breeding_schemes:
        if isinstance(breeding_scheme, SexedBreedingScheme):
            breeding_scheme = breeding_scheme.breeding_scheme()
        expected_offspring = offspring_per_scheme[breeding_scheme]
        objective_coefficients.append(
            expected_offspring.total_n  # litter size
        )

        n_per_genotype = expected_offspring.n_per_genotype
        proportion_male = expected_offspring.proportion_male

        proportion_of_sex = {
            "m": proportion_male,
            "f": 1 - proportion_male,
            None: 1,  # All animals are included when no sex is specified
        }

        for i, (genotype, sex) in enumerate(constraint_genotypes):
            constraint_coefficients[i].append(
                n_per_genotype.get(genotype, 0) * proportion_of_sex[sex]
            )

    required_n_constraints = LinearConstraint(
        A=constraint_coefficients,
        lb=constraint_lower_limits,
        ub=np.inf,  # no upper limit on values
    )

    max_matings_per_breeder = 1
    if available_breeding_stock is not None:
        max_matings_per_breeder = max(
            1, timings.max_matings_per_male, timings.max_litters_per_female
        )

    # use each breeder once, then allow more matings per breeder
    solutions = []
    for n_matings_per_breeder in range(1, max_matings_per_breeder + 1):
        # breeders can't mate after a specified age
        n_per_male = min(n_matings_per_breeder, timings.max_matings_per_male)
        n_per_female = min(
            n_matings_per_breeder, timings.max_litters_per_female
        )
        stock_constraints = []
        if available_breeding_stock is not None:
            for genotype, stock in available_breeding_stock.items():
                females = []
                males = []
                for scheme in breeding_schemes:
                    if isinstance(scheme, SexedBreedingScheme):
                        females.append(int(scheme.female_genotype == genotype))
                        males.append(int(scheme.male_genotype == genotype))
                stock_constraints.append(
                    LinearConstraint(
                        males, ub=stock.n_males * n_per_male, lb=0
                    )
                )
                stock_constraints.append(
                    LinearConstraint(
                        females, ub=stock.n_females * n_per_female, lb=0
                    )
                )

        # By default milp has bounds of 0-infinity for variables (i.e. the
        # n_matings) so no need to specify further here.
        optimised_result = milp(
            objective_coefficients,
            integrality=1,  # returned values for n of matings must be integers
            constraints=[required_n_constraints, *stock_constraints],
            options={"mip_rel_gap": 0},
        )
        if optimised_result.success:
            solutions.append(optimised_result)

    # MILP has status 2 = infeasible. From a too low stock count.
    if available_breeding_stock is not None and optimised_result.status == 2:
        raise ValueError(
            "Not enough breeders in stock to produce the required animals"
        )

    if (optimised_result.status != 0) or (not optimised_result.success):
        raise ValueError(
            f"Number of matings couldn't be optimised: "
            f"{optimised_result.message}"
        )

    # min returns the first of any ties, so the fewest matings per breeder
    best_solution = min(solutions, key=lambda x: round(x.fun, 6))

    # Output number of matings are forced to be whole numbers
    # (with integrality=1 option above), but are still returned as floats,
    # so convert to true int(). Breeding schemes with 0 matings are left out,
    # to make the output easier to read at a glance.
    n_matings_per_scheme: dict[BreedingScheme | SexedBreedingScheme, int] = {}
    for scheme, n_matings in zip(breeding_schemes, best_solution.x):
        if round(n_matings) == 0:
            continue
        n_matings_per_scheme[scheme] = round(n_matings)

    return n_matings_per_scheme


def _get_sexed_breeding_schemes_from_stock(
    available_breeding_stock: dict[tuple[Genotype, ...], SexSplit],
    required_n_per_genotype: dict[tuple[Genotype, ...], int | SexSplit],
    offspring_per_scheme: dict[BreedingScheme, ExpectedOffspring],
) -> list[SexedBreedingScheme]:
    """Get every SexedBreedingScheme that can be set up from the stock.

    Parameters
    ----------
    available_breeding_stock : dict[tuple[Genotype, ...], SexSplit]
        Breeders in stock per genotype, as a SexSplit of (n_males,
        n_females).
    required_n_per_genotype : dict[tuple[Genotype, ...], int | SexSplit]
        The required number of individuals per genotype.
    offspring_per_scheme : dict[BreedingScheme, ExpectedOffspring]
        The estimated number of offspring produced per mating of each
        breeding scheme

    Returns
    -------
    list[SexedBreedingScheme]
        Every SexedBreedingScheme that can be set up from the stock

    Raises
    ------
    ValueError
        If breeding schemes or required genotypes cannot be produced from
        available_breeding_stock.
    """

    # pair each male genotype in stock with each female genotype in stock
    sorted_stock = sorted(available_breeding_stock.items())
    sexed_breeding_schemes = []
    for male_genotype, male_stock in sorted_stock:
        for female_genotype, female_stock in sorted_stock:
            scheme = BreedingScheme(male_genotype, female_genotype)
            if (
                male_stock.n_males > 0
                and female_stock.n_females > 0
                and scheme in offspring_per_scheme
            ):
                sexed_breeding_schemes.append(
                    SexedBreedingScheme(male_genotype, female_genotype)
                )

    if not sexed_breeding_schemes:
        raise ValueError(
            "No breeding scheme can be set up from the available breeding "
            "stock"
        )

    # Check that the selected genotype can be produced from the available stock
    # e.g. WT stock can not be produced from exclusively HOM stock.
    breedable_genotypes = set()
    for sexed_breeding_scheme in sexed_breeding_schemes:
        n_per_genotype = offspring_per_scheme[
            sexed_breeding_scheme.breeding_scheme()
        ].n_per_genotype
        for genotype, n_offspring in n_per_genotype.items():
            if n_offspring > 0:
                breedable_genotypes.add(genotype)

    for genotype, required_n in required_n_per_genotype.items():
        if required_n in (0, SexSplit(0, 0)):
            continue
        if genotype not in breedable_genotypes:
            raise ValueError(
                f"Can't breed {Genotype.to_string(genotype)} from the "
                "available breeding stock"
            )

    return sexed_breeding_schemes
