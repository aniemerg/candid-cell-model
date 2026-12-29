"""Reactome R-HSA-2684507. PMID 8609172 supports presentation
of FGF2 by syndecans 1, 2 and 4 in K562 cells. Select SDC1 with
one effective HS contact, as in its collagen model. Assume steric
exclusion at that contact. Borrow 1 T encounter at unit ligand
and 2 T residence from generic HS capture. Keep this intact SDC1
cohort separate from the HPSE tracer chains and omit receptor
transfer during this binding comparison. Vary collagen I at fixed
SDC1 and FGF2. Compare free ligand for perlecan and FGFR2c while
counting one ligand and one syndecan in each complex.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_sdc1 import MatrixContact, surface
from runs.contributions.l05_hpse import fgf2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SyndecanFgfContact(MatrixContact):
    source = __doc__


bound = cell.stock(cytosol, "sdc1_hs_fgf2", U)
parts: tuple[Component, ...] = (
    SyndecanFgfContact(receptor=surface, matrix=fgf2, bound=bound),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
