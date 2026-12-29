"""Compare full-length TrkB occupancy and downstream S6K1 marking
at equal mature ligand input with variable TrkB.T1. Count bound,
internal and deposited as one dimer each in the BDNF balance. Count
free, bound, internal and returning as truncated receptor pairs.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_bdnf_s6 import ligand
from runs.contributions.l11_colec12 import CollectinUptake
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TruncatedTrkReturn(CollectinUptake):
    source = (
        "P23560 PMC2685694 neuronal TrkB.T1 internalization and "
        "efficient Hrs-independent recycling. Assume coexpression "
        "and homotypic pairs with no kinase output. Leave other "
        "signaling unresolved. Borrow l05_bdnf_s6 1 T unit encounter "
        "and 2 T escape, COLEC12 uptake and return with one T per "
        "stage. Assume separation in endosomes, tracking deposited "
        "BDNF before any further processing. Closed receptor pulse."
    )


free, bound, internal, returning, deposited = (
    cell.stock(cytosol, name, U) for name in (
        "surface_trkb_t1_pairs", "bdnf_trkb_t1_pairs", "internal_bdnf_trkb_t1_pairs",
        "recycling_trkb_t1_pairs", "endosomal_bdnf_from_trkb_t1",
    )
)
parts: tuple[Component, ...] = (
    TruncatedTrkReturn(outside=ligand, site=free, bound=bound, internal=internal,
                       vacant=returning, delivered=deposited),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, bound, internal, returning, deposited)}
