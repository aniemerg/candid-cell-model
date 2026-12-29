"""PMID 25959397, embryonic stem cell and zebrafish differentiation.
Conditional extrapolation to a human progenitor with nuclear LOXL2.
Keep extracellular collagen oxidase separate. Assume the accessible
SETD7 product is eligible and oxidation excludes further recruitment
during this pulse. Count one TAF10 irrespective of modification, track
loss of enriched Pol II binding rather than assigning a target promoter.
Assume rapid gas and peroxide exchange, water buffered and unresolved
leaving amine. Borrow the collagen route's 0.25/T unit enzyme and
oxygen scale, not a measured nuclear rate. Cap access at two unit
recruitments per T."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from cellmodel import move, share, proportional
from runs.contributions.l02_setd7 import me1
from runs.contributions.l10_maoa import oxygen, cytosolic


class TafOxidation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(methyl, capacity=limit * methyl, grant=proportional)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    oxidize = cycle(rate=activity * active * methyl * oxygen,
                    per_cycle=[move(1, methyl, oxidized), spend(1, oxygen),
                               form(1, peroxide)], publish_extent=True)


active = cell.stock(nucleus, "nuclear_active_loxl2", U)
oxidized = cell.stock(nucleus, "oxidized_taf10", U)
reaction = TafOxidation(
    active=active,
    oxidized=oxidized,
    methyl=me1,
    oxygen=oxygen,
    peroxide=cytosolic,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    oxidized: 0 * U,
}
