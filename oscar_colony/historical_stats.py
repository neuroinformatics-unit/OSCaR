import logging
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from oscar_colony.breeding_scheme import (
    UNKNOWN_GENOTYPE,
    BreedingScheme,
    Genotype,
)

logger = logging.getLogger(__name__)


@dataclass
class BreedingSchemeStatistics:
    n_breeding_pairs: int = 0
    n_successful_matings: int = 0
    average_litter_size: float = 0
    proportion_male: float = 0
    average_n_litters_per_pair: float = 0
    total_n_offspring: int = 0
    total_n_genotyped_offspring: int = 0
    total_n_sexed_offspring: int = 0
    n_offspring_per_genotype: dict[tuple[Genotype, ...], int] = field(
        default_factory=dict
    )
    proportion_offspring_per_genotype: dict[tuple[Genotype, ...], float] = (
        field(default_factory=dict)
    )


@dataclass
class LineStatistics:
    line_name: str
    mutations: list[str] = field(default_factory=list)
    n_mutations: int = 0
    total_n_offspring: int = 0
    total_n_genotyped_offspring: int = 0
    total_n_sexed_offspring: int = 0
    total_n_offspring_per_genotype: dict[tuple[Genotype, ...], int] = field(
        default_factory=dict
    )
    total_n_successful_matings: int = 0
    average_litter_size: float = 0
    proportion_male: float = 0

    stats_per_breeding_scheme: dict[
        BreedingScheme, BreedingSchemeStatistics
    ] = field(default_factory=dict)

    def create_n_per_genotype_df(self) -> pd.DataFrame:
        """
        Create a DataFrame from total_n_offspring_per_genotype.

        Columns are: 'Genotype' and 'N offspring'.
        """

        n_per_genotype = self.total_n_offspring_per_genotype
        if len(n_per_genotype) == 0:
            raise ValueError(
                f"No genotyped offspring for {self.line_name} found"
            )

        n_per_genotype_df = pd.DataFrame(
            n_per_genotype.items(),
            columns=("Genotype", "N offspring"),
        )
        n_per_genotype_df["Genotype"] = n_per_genotype_df["Genotype"].apply(
            Genotype.to_string
        )

        return n_per_genotype_df

    def create_scheme_summary_df(
        self, decimal_places: int | None = None
    ) -> pd.DataFrame:
        """Create a DataFrame from stats_per_breeding_scheme containing
        summary stats.

        Columns are: "Scheme", "N breeding pairs", "Total successful matings",
        "Average litter size", "Average litters per pair", "Total offspring",
        "Total genotyped offspring"

        Parameters
        ----------
        decimal_places : int | None, optional
            Number of decimal places to round float values to

        Returns
        -------
        pd.DataFrame
            Summary stats for each breeding scheme
        """

        if len(self.stats_per_breeding_scheme) == 0:
            raise ValueError(f"No breeding schemes for {self.line_name} found")

        scheme_summary_rows = []
        for scheme, stats in self.stats_per_breeding_scheme.items():
            scheme_summary_rows.append(
                [
                    scheme,
                    stats.n_breeding_pairs,
                    stats.n_successful_matings,
                    stats.average_litter_size,
                    stats.average_n_litters_per_pair,
                    stats.total_n_offspring,
                    stats.total_n_genotyped_offspring,
                    stats.total_n_sexed_offspring,
                    stats.proportion_male,
                ]
            )

        scheme_summary_df = pd.DataFrame(
            scheme_summary_rows,
            columns=[
                "Scheme",
                "N breeding pairs",
                "Total successful matings",
                "Average litter size",
                "Average litters per pair",
                "Total offspring",
                "Total genotyped offspring",
                "Total sexed offspring",
                "Proportion male offspring",
            ],
        )

        if decimal_places is not None:
            scheme_summary_df = scheme_summary_df.round(
                decimals=decimal_places
            )

        return scheme_summary_df

    def create_scheme_number_df(self) -> pd.DataFrame:
        """
        Create a DataFrame from stats_per_breeding_scheme, summarising the
        number of offspring per genotype.

        Columns are: 'Scheme', followed by one column per expected genotype
        e.g. 'wt_het' / 'wt_hom'...
        """
        return self._create_scheme_genotype_df(use_number=True)

    def create_scheme_proportion_df(
        self, decimal_places: int | None = None
    ) -> pd.DataFrame:
        """
        Create a DataFrame from stats_per_breeding_scheme, summarising the
        proportion of offspring per genotype.

        Columns are: 'Scheme', followed by one column per expected genotype
        e.g. 'wt_het' / 'wt_hom'...

        Parameters
        ----------
        decimal_places : int | None, optional
            Number of decimal places to round float values to

        Returns
        -------
        pd.DataFrame
            Proportion of genotype per breeding scheme
        """
        return self._create_scheme_genotype_df(
            use_number=False, decimal_places=decimal_places
        )

    def _create_scheme_genotype_df(
        self, use_number: bool = True, decimal_places: int | None = None
    ) -> pd.DataFrame:
        """
        Create a DataFrame of number or proportion per genotype
        per breeding scheme.

        Parameters
        ----------
        use_number : bool, optional
            When True, uses n_offspring_per_genotype. When False,
            uses proportion_offspring_per_genotype.

        decimal_places : int | None, optional
            Number of decimal places to round float values to

        Returns
        -------
        pd.DataFrame
            DataFrame summarising number/proportion per genotype
        """

        if len(self.stats_per_breeding_scheme) == 0:
            raise ValueError(f"No breeding schemes for {self.line_name} found")

        scheme_dfs = []
        for scheme, stats in self.stats_per_breeding_scheme.items():
            if use_number:
                # Read as float, so all columns in the final df have consistent
                # dtype. Otherwise, those with missing values (NaN) end up as
                # float and the rest as int, which complicates downstream
                # processing.
                genotype_df = pd.DataFrame(
                    [stats.n_offspring_per_genotype], dtype="float"
                )
            else:
                genotype_df = pd.DataFrame(
                    [stats.proportion_offspring_per_genotype]
                )

            genotype_df["Scheme"] = scheme
            scheme_dfs.append(genotype_df)

        scheme_genotype_df = pd.concat(scheme_dfs).reset_index(drop=True)
        scheme_genotype_df.columns = [
            Genotype.to_string(col_name) if col_name != "Scheme" else col_name
            for col_name in scheme_genotype_df.columns
        ]

        # Put scheme as first column, and rest of genotypes in
        # alphabetical order
        sorted_genotype_cols = sorted(
            scheme_genotype_df.loc[
                :, scheme_genotype_df.columns != "Scheme"
            ].columns
        )
        scheme_genotype_df = scheme_genotype_df[
            ["Scheme", *sorted_genotype_cols]
        ]

        if decimal_places is not None:
            scheme_genotype_df = scheme_genotype_df.round(
                decimals=decimal_places
            )

        return scheme_genotype_df


def calculate_historical_stats_for_line(
    standardised_data: pd.DataFrame, line_name: str
) -> LineStatistics:
    """Calculate summary statistics for a specific line from standardised
    historical data.

    Parameters
    ----------
    standardised_data : pd.DataFrame
        Standardised historical data e.g. from standardise_pyrat_csv
    line_name : str
        Name of line

    Returns
    -------
    LineStatistics
        Summary statistics for the given line
    """

    line_data = standardised_data.loc[
        standardised_data.line_name == line_name, :
    ].copy()
    if len(line_data) == 0:
        raise ValueError(f"No data for {line_name} found")

    logger.info(
        f"Calculating historical stats for line '{line_name}' with "
        f"{len(line_data)} offspring records"
    )

    # Stats treat unknown genotypes the same as missing ones
    genotype_cols = line_data.filter(regex=r"^genotype_").columns
    line_data[genotype_cols] = line_data[genotype_cols].replace(
        UNKNOWN_GENOTYPE, np.nan
    )

    data_with_schemes = line_data.dropna(
        subset=["genotype_father", "genotype_mother"]
    ).copy()
    data_with_schemes["breeding_scheme"] = data_with_schemes.apply(
        _create_breeding_scheme, axis=1, result_type="reduce"
    )

    # Get mutation column names in numeric order e.g. mutation_1, mutation_2...
    mutation_cols = sorted(line_data.filter(regex=r"^mutation_\d+$").columns)
    mutations = line_data[mutation_cols].iloc[0].dropna().tolist()

    line_stats = LineStatistics(
        line_name=line_name,
        mutations=mutations,
        n_mutations=line_data.n_mutations.iloc[0],
        total_n_offspring=len(line_data),
        total_n_genotyped_offspring=sum(~line_data.genotype_offspring.isna()),
    )

    for breeding_scheme in data_with_schemes["breeding_scheme"].unique():
        breeding_scheme_data = data_with_schemes.loc[
            data_with_schemes.breeding_scheme == breeding_scheme, :
        ]
        scheme_stats = _historical_stats_for_breeding_scheme(
            breeding_scheme_data
        )

        line_stats.stats_per_breeding_scheme[breeding_scheme] = scheme_stats

    # Count line totals over every offspring
    line_stats.total_n_successful_matings = _calc_n_successful_matings(
        line_data
    )
    genotypes = line_data.genotype_offspring.dropna().apply(
        Genotype.from_string
    )
    line_stats.total_n_offspring_per_genotype = (
        genotypes.groupby(genotypes).size().to_dict()
    )

    n_offspring_with_mother = (
        line_data.filter(regex=r"^ID_mother_").notna().any(axis=1).sum()
    )
    if line_stats.total_n_successful_matings > 0:
        line_stats.average_litter_size = (
            n_offspring_with_mother / line_stats.total_n_successful_matings
        )

    sex_counts = line_data["offspring_sex"].value_counts()
    _calc_proportion_of_males(sex_counts, line_stats)

    return line_stats


def _create_breeding_scheme(row: pd.Series) -> BreedingScheme:
    return BreedingScheme(row.genotype_father, row.genotype_mother)


def _historical_stats_for_breeding_scheme(
    scheme_data: pd.DataFrame,
) -> BreedingSchemeStatistics:
    """Calculate summary statistics for an individual breeding scheme
    (within a specific line).

    This accounts for multiple parents by adjusting the 'n_breeding_pairs' and
    'n_successful_matings'. The total breeding pairs are all unique
    combinations of father id x mother id, while the number of successful
    matings are unique combinations of mother_id x date of birth.
    For example, a scheme with two rows, each with the same two mothers and one
    father, but different dates of birth, would be counted as 2 breeding pairs,
    and 4 successful matings.

    Parameters
    ----------
    scheme_data : pd.DataFrame
        Dataframe of data for a single breeding scheme and line

    Returns
    -------
    BreedingSchemeStatistics
        Summary statistics for the breeding scheme
    """
    stats = BreedingSchemeStatistics()
    logger.debug(
        f"Calculating stats for breeding scheme "
        f"{scheme_data['breeding_scheme'].iloc[0]} "
        f"with {len(scheme_data)} offspring rows"
    )

    father_cols = [
        c for c in scheme_data.columns if c.startswith("ID_father_")
    ]
    mother_cols = [
        c for c in scheme_data.columns if c.startswith("ID_mother_")
    ]

    # breeding pairs: all unique (father_id, mother_id) combinations.
    # This takes the cartesian product of fathers x mothers per row,
    # removing any duplicates
    father_combos = (
        scheme_data[father_cols]
        .melt(ignore_index=False, value_name="father_id")
        .dropna()
    )
    mother_combos = (
        scheme_data[mother_cols]
        .melt(ignore_index=False, value_name="mother_id")
        .dropna()
    )
    breeding_pairs = father_combos[["father_id"]].merge(
        mother_combos[["mother_id"]], left_index=True, right_index=True
    )
    stats.n_breeding_pairs = breeding_pairs.drop_duplicates().shape[0]

    stats.n_successful_matings = _calc_n_successful_matings(scheme_data)
    stats.total_n_offspring = len(scheme_data)

    genotyped_rows = scheme_data.loc[~scheme_data.genotype_offspring.isna()]
    stats.total_n_genotyped_offspring = len(genotyped_rows)

    # litter size calculations use total_no_offspring (including
    # un-genotyped individuals)
    stats.average_litter_size = (
        stats.total_n_offspring / stats.n_successful_matings
    )

    sex_counts = scheme_data["offspring_sex"].value_counts()
    _calc_proportion_of_males(sex_counts, stats)

    stats.average_n_litters_per_pair = (
        stats.n_successful_matings / stats.n_breeding_pairs
    )

    # convert string representation e.g. wt_hom_het to tuple representation
    # of genotype: (Genotype.WT, Genotype.HOM, Genotype.HET)
    genotyped_rows["genotype_offspring"] = genotyped_rows[
        "genotype_offspring"
    ].apply(Genotype.from_string)

    # Number and proportion of offspring per genotype
    stats.n_offspring_per_genotype = (
        genotyped_rows.groupby("genotype_offspring").size().to_dict()
    )

    for genotype, n_offspring in stats.n_offspring_per_genotype.items():
        # Proportions use total_n_genotyped_offspring (excluding un-genotyped)
        proportion = n_offspring / stats.total_n_genotyped_offspring
        stats.proportion_offspring_per_genotype[genotype] = proportion
    return stats


def _calc_n_successful_matings(data: pd.DataFrame) -> int:
    """Count successful matings as unique (mother_id, date_of_birth) pairs."""

    mother_cols = [c for c in data.columns if c.startswith("ID_mother_")]
    mothers_with_date = (
        data[mother_cols + ["date_of_birth"]]
        .melt(
            id_vars=["date_of_birth"],
            value_vars=mother_cols,
            value_name="mother_id",
        )
        .dropna(subset=["mother_id"])
    )
    return (
        mothers_with_date[["mother_id", "date_of_birth"]]
        .drop_duplicates()
        .shape[0]
    )


def _calc_proportion_of_males(
    sex_counts: pd.Series,
    summary_stats: BreedingSchemeStatistics | LineStatistics,
) -> None:
    """Calculate the proportion of males with a recorded sex

    Parameters
    ----------
    sex_counts : pd.Series
        A series containing the number of male and female offspring from data
        sorted by line name or breeding scheme
    summary_stats : BreedingSchemeStatistics | LineStatistics
        A class containing the summary stats for either line name or breeding
        scheme
    """

    n_male_offspring = int(sex_counts.get("m", 0))
    summary_stats.total_n_sexed_offspring = n_male_offspring + int(
        sex_counts.get("f", 0)
    )
    if summary_stats.total_n_sexed_offspring > 0:
        summary_stats.proportion_male = (
            n_male_offspring / summary_stats.total_n_sexed_offspring
        )
