"""O15063. Compare CYFIP1 access to RAC1 and ACAP2 access to
RAB35 as a finite GARRE1 cohort redistributes. Count one GTP
and one GTPase per held effector. No nucleotide turnover during
residence. No direct change in ciliary cargo flux assigned.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_armus import rac
from runs.contributions.l11_tbc1d10b import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MiniBarContact(TransContact):
    source = (
        "PMID 37875118 MiniBAR dual Rac1 and Rab35 effector in "
        "ciliogenesis. Select accessible GTP forms and model reversible "
        "partition between separate membrane neighborhoods. Exclusive "
        "occupancy is a spatial limiting case, no shared epitope inferred. "
        "Borrow Rac1 effector 1/(U T) association and 2 T residence "
        "from l06_cyfip1 at unit partners for both contacts."
    )


free, cortical, endosomal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mobile_garre1", "garre1_rac1_gtp", "garre1_rab35_gtp",
))
parts: tuple[Component, ...] = (
    Access(pool=free).named("mobile_garre1_access"),
    MiniBarContact(receptor=free, sites=rac, occupied=cortical).named("garre1_rac1"),
    MiniBarContact(receptor=free, sites=active, occupied=endosomal).named("garre1_rab35"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
