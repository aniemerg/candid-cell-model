"""R-HSA-8853503, PMID 26235645 mammalian precursor processing.
Use a post-translational UBA80 pulse and two cytosolic alternatives.
Keep the released ribosomal protein separate from assembled 40S.
Every fusion, including USP9X-bound, contains one eS31 and one Ub.
Free Ub feeds E1. Occupied USP9X cannot also release PEX5 or PEX5L.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_usp9x import ReleaseReceptor, usp9x
from runs.contributions.l09_uchl3 import Deconjugation, active, ubiquitin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Uba80Capture(ReleaseReceptor):
    source = (
        "Borrow PEX5 recovery timing, 2/(U T) association and 2/T "
        "cleavage. Here the substrate bond is a peptide linkage. "
        "Buffer water and neglect escape before cleavage."
    )


class Uba80Cleavage(Deconjugation):
    source = "Borrow UCHL3 1/(U T) dilute adduct turnover for accessible precursor."


fusion = cell.stock(cytosol, "rps27a_ub_es31_precursor", U)
bound = cell.stock(cytosol, "usp9x_rps27a", U)
es31 = cell.stock(cytosol, "released_es31", U)
parts: tuple[Component, ...] = (
    Uba80Capture(enzyme=usp9x, client=fusion, bound=bound, receptor=es31, ub=ubiquitin),
    Uba80Cleavage(enzyme=active, adduct=fusion, peptide=es31, free=ubiquitin),
    Access(pool=fusion).named("rps27a_access"),
)
start: dict[Stock, Quantity] = {fusion: 0 * U, bound: 0 * U, es31: 0 * U}
