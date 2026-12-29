"""Q9Y680 ER FKBP7. Mouse FKBP23 suppresses bound BiP ATPase
(PMID 17223077) and catalyzes prolyl isomerization (PMID 21527244).
Borrow this mechanism conditionally for human BiP. Lump the suppressed
conformer into a 1:1 complex unavailable to ATP-driven client capture.
Release restores capture competence. This limiting approximation assumes
complete suppression during residence, fixed luminal calcium and no
persistent conformer memory. Match l05_ficd's ER stock convention.

Assume association 1/(U T), dissociation 1/T and free pool access
2/T. Free plus bound FKBP7 changes only by supply and free loss.
BiP counts once across reserve, free, client and FKBP7 complexes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_ficd import bip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FKBP7Occupancy(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)
    free_access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    suppress = cycle(rate=association * enzyme * available,
                     per_cycle=[spend(1, enzyme), spend(1, available), form(1, complexed)],
                     publish_extent=True)
    recover = cycle(rate=release * complexed,
                    per_cycle=[spend(1, complexed), form(1, enzyme), form(1, available)],
                    publish_extent=True)


active = cell.stock(cytosol, "er_free_fkbp7", U)
bound = cell.stock(cytosol, "er_fkbp7_bip", U)
route = FKBP7Occupancy(enzyme=active, available=bip, complexed=bound)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume ER delivery maintaining 1 U free."),
    degradation(active, 0.1 / T, source="Assume 10 T mean lifetime outside complexes."),
)
start: dict[Stock, Quantity] = {active: 1 * U, bound: 0 * U}
