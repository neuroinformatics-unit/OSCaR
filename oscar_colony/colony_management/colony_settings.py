"""Settings that can be applied across all colony management software."""

from enum import StrEnum


class WildtypeSymbol(StrEnum):
    """Which of the ambiguous +/+ and -/- genotypes represents wildtype.

    Some colony management instances record genotypes as +/+ or -/-, without
    stating which is wildtype. Whichever symbol is chosen as wildtype,
    the other is treated as homozygous.
    """

    PLUS = "+/+"
    MINUS = "-/-"
