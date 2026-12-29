"""UPB-O75694-Q53GS7. Human GLE1B targeting requires NUP155 and
NUP42 contacts (PMID 14645504, 15703211). Count one accessible
paired site, not a free NUP155 molecule, on already assembled pores.
This does not remove an inner ring subunit or imply a stable binary
nucleoporin complex. DDX19 reads the same pore GLE1 as before.

At fixed total GLE1 vary vacant sites and compare TAP recycling
and cap reporter release. Bound plus vacant and bound plus mobile
are conserved separately over short shuttling intervals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_ddx19b import gle1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Gle1Exchange(Component):
    source = (
        "Assume one T residence and equal return at 1 U mobile "
        "GLE1B and 1 U spare sites to preserve 1 U bound initially. "
        "Lump nucleocytoplasmic exchange into the mobile pool. "
        "No stoichiometry per pore or hepatocyte abundance conversion."
    )
    mobile: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=association * mobile * site,
                 per_cycle=[move(1, mobile, bound), spend(1, site)], publish_extent=True)
    depart = cycle(rate=dissociation * bound, per_cycle=[move(1, bound, mobile), form(1, site)])


mobile = cell.stock(cytosol, "mobile_gle1b", U)
vacant = cell.stock(cytosol, "npc_vacant_nup155_nup42_sites", U)
parts: tuple[Component, ...] = (Gle1Exchange(mobile=mobile, site=vacant, bound=gle1),)
start: dict[Stock, Quantity] = {mobile: 1 * U, vacant: 1 * U}
