"""R-HSA-9631068, PMID 21238931 and PMC5000059 support direct
HSC70 binding to late endosomal phosphatidylserine. Reuse the
presented GAPDH comparison substrate. During docking the same
complex cannot enter LAMP2A and the lipid cannot return via PDZD8.
Stop at reversible surface binding before inward budding.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lamp2a import presented
from runs.contributions.l05_pdzd8 import late_ps
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalPresentation(Component):
    source = (
        "Assume one accessible PS equivalent per cargo-loaded HSPA8, "
        "without assigning a physical lipid footprint. Borrow LAMP2A "
        "encounter and escape scales of 1/(U T) and 0.5/T. Assume "
        "permissive chaperone state and no nucleotide exchange here."
    )
    complexed: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * complexed * lipid,
                 per_cycle=[move(1, complexed, held), spend(1, lipid)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, complexed), form(1, lipid)])


held = cell.stock(cytosol, "late_ps_hspa8_gapdh", U)
parts: tuple[Component, ...] = (
    EndosomalPresentation(complexed=presented, lipid=late_ps, held=held),
    Access(pool=presented).named("hspa8_gapdh_access"),
    Access(pool=late_ps).named("late_ps_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
