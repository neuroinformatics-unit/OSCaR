import itertools
import logging
from enum import IntEnum
from typing import Self

import numpy as np

logger = logging.getLogger(__name__)


class Genotype(IntEnum):
    """Genotype status: homozygous (HOM), heterozygous (HET) or WT (wildtype).

    Each animal will have two copies (alleles) of a particular gene - each
    being either wildtype or mutated. The value of the enum is the number of
    mutated copies for that genotype.
    """

    WT = 0
    HET = 1
    HOM = 2

    def __str__(self):
        return self.name

    @classmethod
    def from_string(cls, genotype_str: str) -> tuple[Self, ...]:
        """Create a tuple of Genotype from a string representation.

        E.g. wt_het_hom -> (Genotype.WT, Genotype.HET, Genotype.HOM)

        Parameters
        ----------
        genotype_str : str
            String representing 1 or multiple genotypes. Each should be
            wt, het or hom separated by an underscore.

        Returns
        -------
        tuple[Self, ...]
            Converted tuple of genotypes
        """
        genotype_strings = genotype_str.split("_")
        genotypes = [
            cls[genotype_string.upper()]
            for genotype_string in genotype_strings
        ]
        return tuple(genotypes)

    @classmethod
    def to_string(cls, genotype_tuple: tuple[Self, ...]) -> str:
        """Create a string representation from a tuple of genotypes.

        E.g. (Genotype.WT, Genotype.HET, Genotype.HOM) -> wt_het_hom

        Parameters
        ----------
        genotype_tuple : tuple[Self, ...]
            Tuple of Genotype

        Returns
        -------
        str
            String corresponding to the input tuple. This will be one or more
            wt, het or hom separated by an underscore.
        """
        genotype_strings = [
            genotype.name.lower() for genotype in genotype_tuple
        ]
        return "_".join(genotype_strings)


class SexedBreedingScheme:
    """
    Class representing a particular breeding scheme delineated by sex.

    e.g. male het x female hom, or male hom x female het"""

    def __init__(
        self,
        male_genotype: tuple[Genotype, ...],
        female_genotype: tuple[Genotype, ...],
    ):
        """Create a pairing of male and female genotype.

        Parameters
        ----------
        male_genotype : tuple[Genotype, ...]
            Genotype of the male parent
        female_genotype : tuple[Genotype, ...]
            Genotype of the female parent

        Raises
        ------
        ValueError
            If the parent genotypes don't have the same length
        """

        if len(male_genotype) != len(female_genotype):
            raise ValueError(
                "Both parents must have a genotype of the same length"
            )

        self.male_genotype = male_genotype
        self.female_genotype = female_genotype

    def __repr__(self):
        male_str = Genotype.to_string(self.male_genotype)
        female_str = Genotype.to_string(self.female_genotype)

        return f"male {male_str} x female {female_str}"

    def breeding_scheme(self) -> "BreedingScheme":
        """Convert to a BreedingScheme, which doesn't track sex."""
        return BreedingScheme(self.male_genotype, self.female_genotype)


class BreedingScheme:
    """
    Class representing a particular breeding scheme, i.e. the breeding
    of two specific parent genotypes.

    A breeding scheme doesn't specify which parent genotype is male
    and which is female. This means, for example, male WT x female HOM is
    treated the same as male HOM x female WT.
    """

    def __init__(
        self,
        parent_1_genotype: tuple[Genotype, ...] | str,
        parent_2_genotype: tuple[Genotype, ...] | str,
    ):
        """Create a breeding scheme with two parent genotypes.

        Parameters
        ----------
        parent_1_genotype : tuple[Genotype, ...] | str
            Genotype of parent 1 either as a tuple of Genotypes or as a
            string representation like het_hom_het
        parent_2_genotype : tuple[Genotype, ...] | str
            Genotype of parent 2 either as a tuple of Genotypes or as a
            string representation like het_hom_het

        Raises
        ------
        ValueError
            If the parent genotypes don't have the same length
        """

        if isinstance(parent_1_genotype, str):
            parent_1_genotype = Genotype.from_string(parent_1_genotype)

        if isinstance(parent_2_genotype, str):
            parent_2_genotype = Genotype.from_string(parent_2_genotype)

        if len(parent_1_genotype) != len(parent_2_genotype):
            raise ValueError(
                "Both parents must have a genotype of the same length"
            )

        self.parent_1_genotype = parent_1_genotype
        self.parent_2_genotype = parent_2_genotype
        self.n_mutations = len(self.parent_1_genotype)

    def __eq__(self, other):
        # The order of parent 1 vs parent 2 doesn't matter. Breeding
        # schemes are equal if they are combining the same two genotypes
        # in any order.
        return set([self.parent_1_genotype, self.parent_2_genotype]) == set(
            [other.parent_1_genotype, other.parent_2_genotype]
        )

    def __hash__(self):
        # Hash should be equal if the breeding scheme combines the same
        # two genotypes in any order.
        genotypes = sorted([self.parent_1_genotype, self.parent_2_genotype])
        return hash(tuple(genotypes))

    def __repr__(self):
        # sort so that the same breeding scheme always get the same str
        # representation, regardless of parent genotype order
        parent_genotypes = sorted(
            [self.parent_1_genotype, self.parent_2_genotype]
        )
        parent_1_str = Genotype.to_string(parent_genotypes[0])
        parent_2_str = Genotype.to_string(parent_genotypes[1])

        return f"{parent_1_str} x {parent_2_str}"

    def mendelian_ratio(self) -> dict[tuple[Genotype, ...], float]:
        """Calculate the theoretical mendelian ratio for this breeding scheme.

        Returns
        -------
        dict[tuple[Genotype, ...], float]
            Returns a dictionary with keys being the possible genotypes of
            offspring, and values the expected proportion of offspring of
            that genotype.
        """

        # For each parent, determine all the combinations of alleles they
        # could pass on to their offspring. This is equivalent to making the
        # header for that parent in a punnet square.
        parent_1_alleles = self._parent_allele_combos(self.parent_1_genotype)
        parent_2_alleles = self._parent_allele_combos(self.parent_2_genotype)

        # All combinations of parent 1 x parent 2. This is equivalent to the
        # contents of a punnet square.
        offspring_combos = itertools.product(
            parent_1_alleles, parent_2_alleles
        )

        # Calculate total numbers for all offspring genotypes
        total_sum = 0
        genotype_sums: dict[tuple[Genotype, ...], int] = {}

        for combo in offspring_combos:
            # each combo is a tuple of two items: the first being the alleles
            # from parent 1, the second being the alleles from parent 2
            offspring_genotype = self._determine_offspring_genotype(
                combo[0], combo[1]
            )

            total_sum += 1

            if offspring_genotype in genotype_sums:
                genotype_sums[offspring_genotype] += 1
            else:
                genotype_sums[offspring_genotype] = 1

        # calculate overall proportion of offspring of each type - termed
        # the 'mendelian ratio'
        mendelian_ratios = {}
        for genotype, n_with_genotype in genotype_sums.items():
            mendelian_ratios[genotype] = n_with_genotype / total_sum

        return mendelian_ratios

    def _parent_allele_combos(
        self, parent_genotype: tuple[Genotype, ...]
    ) -> itertools.product:
        """For a parent, determine all the combinations of alleles they
        could pass on to their offspring.

        Bear in mind that each parent has 2 alleles for each gene, and will
        pass on 1 to their offspring.

        You can think of this like n separate containers (n == number of
        mutations), each with 2 items inside (the alleles). We must generate
        all combos of picking one item from each container.

        Parameters
        ----------
        parent_genotype : tuple[Genotype, ...]
            The genotype of the parent

        Returns
        -------
        itertools.product
            An iterable of all allele combinations they could pass to their
            offspring. Each item is a list of bools with length == the number
            of mutations. e.g. an item of [true, false, true] would mean they
            are mutant for gene 1, wildtype for gene 2 and mutant for gene 3
        """

        alleles = []
        for gene in parent_genotype:
            alleles.append(self._alleles_for_genotype(gene))

        return itertools.product(*alleles)

    def _determine_offspring_genotype(
        self,
        parent_1_alleles: tuple[bool, ...],
        parent_2_alleles: tuple[bool, ...],
    ) -> tuple[Genotype, ...]:
        """Determine the genotype of the offspring, based on the alleles
        it inherited from each parent.

        Parameters
        ----------
        parent_1_alleles : tuple[bool, ...]
            Alleles inherited from parent 1. True = mutated, False = wildtype.
        parent_2_alleles : tuple[bool, ...]
            Alleles inherited from parent 2. True = mutated, False = wildtype.

        Returns
        -------
        tuple[Genotype, ...]
            The genotype of the offspring. The tuple will have length ==
            the number of mutations.
        """

        offspring_genotype = []

        # Loop through each gene, and combine the allele from parent 1 with
        # that from parent 2. The result may be wt, het or hom for each gene.
        for parent_1_allele, parent_2_allele in zip(
            parent_1_alleles, parent_2_alleles
        ):
            n_mutant_copies = np.array(
                [parent_1_allele, parent_2_allele]
            ).sum()
            offspring_genotype.append(Genotype(n_mutant_copies))

        return tuple(offspring_genotype)

    def _alleles_for_genotype(self, genotype: Genotype) -> list[bool]:
        """Return the 2 alleles for the given genotype.

        Parameters
        ----------
        genotype : Genotype
            The genotype

        Returns
        -------
        list[bool]
            The 2 alleles: True = mutated, False = wildtype.
        """
        alleles = [True] * genotype.value
        alleles.extend([False] * (2 - genotype.value))
        return alleles


def generate_breeding_schemes(
    n_mutations: int,
) -> list[BreedingScheme]:
    """Generate all possible combinations of parent1 x parent2 genotype, for
    the given number of mutations.

    Whether mutations come from the father or mother is ignored e.g.
    wt x hom (father x mother) is identical to hom x wt (father x mother), and
    only one of these combinations will be returned.

    Parameters
    ----------
    n_mutations : int
        Number of mutations

    Returns
    -------
    list[BreedingScheme]
        A list where each item is a possible breeding scheme (a cross between
        two specific parent genotypes)
    """

    logger.info(f"Generating breeding schemes for {n_mutations} mutations")
    breeding_schemes = []

    # First, generate all possible genotypes of a single parent.
    single_genotypes = [Genotype.WT, Genotype.HOM, Genotype.HET]
    parent_genotypes = itertools.product(single_genotypes, repeat=n_mutations)

    # Then combine two parents, bearing in mind order doesn't matter e.g.
    # wt x hom == hom x wt
    breeding_combos = itertools.combinations_with_replacement(
        parent_genotypes, 2
    )

    for combo in breeding_combos:
        parent_1 = combo[0]
        parent_2 = combo[1]

        # exclude combos that have wt for the same gene in both parents.
        # e.g. for a 2 mutations scenario, we could generate wt, het x wt, hom.
        # Here, both parents are wt for gene 1, so this is actually a 1
        # mutation scenario and should be excluded.
        if not _breeding_scheme_contains_wt_pairs(parent_1, parent_2):
            breeding_schemes.append(BreedingScheme(parent_1, parent_2))

    logger.info(f"Generated {len(breeding_schemes)} breeding schemes")
    return breeding_schemes


def _breeding_scheme_contains_wt_pairs(
    parent_1_genotype: tuple[Genotype, ...],
    parent_2_genotype: tuple[Genotype, ...],
) -> bool:
    """Check if a given breeding scheme (parent_1 x parent_2) contains pairs of
    wt alleles.

    E.g. wt, het x wt, hom would return true as both parents are wt for the
    first allele.

    Parameters
    ----------
    parent_1_genotype : tuple[Genotype]
        Genotype of parent 1 - tuple of one or more Genotype
        (depending on number of mutations)
    parent_2_genotype : tuple[Genotype]
        Genotype of parent 2 - tuple of one or more Genotype
        (depending on number of mutations)

    Returns
    -------
    bool
        Whether wt pairs are present.
    """

    for parent_1_allele, parent_2_allele in zip(
        parent_1_genotype, parent_2_genotype
    ):
        if parent_1_allele == Genotype.WT and parent_2_allele == Genotype.WT:
            return True

    return False
