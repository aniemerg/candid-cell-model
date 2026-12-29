"""Q8TC05. Compare soluble dimer return and IFT74 loading during
a cytoplasmic MDM1 pulse. Each protected unit retains one existing
polymer dimer equivalent. Release restores access to the basal loss
route. No block on deuterosome assembly inferred from mitotic data.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_ift74 import polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SaxoSixProtection(SkaPairing):
    source = (
        "PMID 26337392 RPE-1 cells, MDM1 microtubule binding and "
        "stabilization at elevated expression. Represent the accessible "
        "noncentriolar fraction only. Assume one footprint per linker, "
        "1/(U T) association, 0.5/T release for protection lasting "
        "half the mean 4 T background polymer residence."
    )


free = cell.stock(cytosol, "mobile_saxo6", U)
protected = cell.stock(cytosol, "saxo6_lattice", U)
parts: tuple[Component, ...] = (SaxoSixProtection(first=free, second=polymer, pair=protected),)
start: dict[Stock, Quantity] = {free: 0 * U, protected: 0 * U}
