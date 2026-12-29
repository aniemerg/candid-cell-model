"""Q5T5A4, PMID 36191189. doi:10.1038/s41421-023-00606-3 Fig 5a
shows a CFAP45/CFAP276 interface within a 48 nm repeat. Transfer
the contact to the motile cilium as an optional B-tubule cohort.
Assume incorporation exposes the existing CFAP45 site for AK8.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_cfap45 import anchor
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class JunctionAssembly(Component):
    source = (
        "Assume one compatible pair per supplied 48 nm position and "
        "stable insertion over the pulse. Pool coassembly as a 1 T "
        "step at unit partners, matching AK8 capture. No catalytic "
        "gain or direct CFAP276 interaction with AK8 assigned."
    )
    site: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    incorporate = cycle(rate=association * site * small * scaffold,
                        per_cycle=[spend(1, site), spend(1, small), spend(1, scaffold),
                                   form(1, available)], publish_extent=True)


position = cell.stock(cilium, "b_tubule_cfap276_position", U)
small = cell.stock(cilium, "unincorporated_cfap276", U)
scaffold = cell.stock(cilium, "unincorporated_cfap45", U)
parts: tuple[Component, ...] = (
    JunctionAssembly(site=position, small=small, scaffold=scaffold, available=anchor).named("cfap276_junctionassembly"),
    # The unincorporated CFAP45 cohort now also feeds the A-tubule CFAP52
    # pairing in l01b_cfap52_cfap45, so the owner publishes a split for the
    # two draws: proportional grants under two pool turnovers per T.
    Access(pool=scaffold).named("unincorporated_cfap45_access"),
)
# Replace preloaded anchor with components and compare AMP occupancy.
# Count one CFAP276 in anchor and both AK8-bound states.
start: dict[Stock, Quantity] = {position: 0 * U, small: 0 * U, scaffold: 0 * U}
