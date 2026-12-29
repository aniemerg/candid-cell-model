"""Q9UK80. PMC2151013 mammalian hepatic chromatin and
nucleosome experiments support USP21 H2A deubiquitylation.
Extrapolate to a human nuclear cohort on accessible K119 sites.
Follow occupancy versus JARID2 and BAP1. Existing histone
writers do not debit free Ub. Record released Ub in a separate
counter for the buffered writer reservoir to avoid generating
additional spendable ubiquitin from that boundary.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus, h2a, h2aub
from runs.protein_turnover import degradation, synthesis


class Usp21Capture(InhibitorBinding):
    source = (
        "Assume one nuclear enzyme per mark at 1/(U T) capture "
        "and 0.5/T release. Bound retains one H2A site and one Ub."
    )


class Usp21Hydrolysis(Component):
    source = (
        "Assume 1 T cleavage as for OTUD3 with buffered water. "
        "No direct H3 modification or promoter activation assigned."
    )
    occupied: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    erase = cycle(rate=turnover * occupied,
                  per_cycle=[move(1, occupied, site), form(1, enzyme), form(1, returned)],
                  publish_extent=True)


active, bound, released = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "active_usp21", "usp21_h2ak119ub", "usp21_returned_histone_ub",
    )
)
parts: tuple[Component, ...] = (
    Usp21Capture(inhibitor=active, partner=h2aub, bound=bound),
    Usp21Hydrolysis(occupied=bound, enzyme=active, site=h2a, returned=released),
    Access(pool=active).named("usp21_access"),
    Access(pool=bound).named("usp21_h2aub_access"),
    synthesis(active, 0 * U / T, source="Optional nuclear USP21 supply."),
    degradation(active, 0.1 / T, source="Borrow 10 T unbound lifetime from USP34."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
