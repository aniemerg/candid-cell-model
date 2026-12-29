"""PMID 22977175 human NOT1:CAF1 structure. doi:10.1038/nsmb.2166
supports TNRC6C recruitment of CCR4–NOT. Follow an optional accessible
scaffold cohort, assuming other NOT subunits permissive. Resolve one
miR-106-bound CNOT6L transcript class as an illustrative substrate.
The other guide classes retain their short-pulse reversible behavior.
Compare CNOT7 available for TOB1 and free miR-106 complexes at matched
RNA with and without scaffold. Count assembled in both protein totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l04_tob1 as caf, l06_cnot6l as target
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GuidedShortening(Component):
    source = (
        "Assume recruitment and hydrolysis over 1 T at unit enzyme. "
        "Borrow 80 to 12 A effective tail transition from TOB1. Recycle "
        "the intact guide complex. Body clearance remains in target."
    )
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    shorten = cycle(rate=activity * enzyme * occupied,
                    per_cycle=[move(1, occupied, inactive), form(1, ready), form(68, amp)],
                    publish_extent=True)


scaffold = cell.stock(cytosol, "available_cnot1", U)
assembled = cell.stock(cytosol, "cnot1_cnot7", U)
parts: tuple[Component, ...] = (
    CapPartner(cap=scaffold, partner=caf.cnot7, occupied=assembled).named("cnot1_caf1_assembly"),
    Access(pool=target.held).named("cnot6l_mir106_access"),
    GuidedShortening(enzyme=assembled, occupied=target.held, inactive=target.inactive,
                     ready=target.competition.ready, amp=caf.amp),
)
start: dict[Stock, Quantity] = {scaffold: 0 * U, assembled: 0 * U}
