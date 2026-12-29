"""Q9Y237 isoform 1. PMID 12860119 human cell evidence implicates
Ser19 in nuclear entry. PMID 19369196 finds unphosphorylated
Par14 on pre-40S and pre-60S. Use a pore-proximal phosphoprotein
pulse and couple phosphate removal to nucleolar access, assuming
rapid phosphate exchange. Phosphatase identity unresolved. Supply
effective active sites only in this scenario. Assume temporary
occupancy before release to existing maturation routes without
assigning a specific isomerization target. Count one Par14 and
one coding set per complex. Borrow 1/T unit input encounters
and 1 T dwell from processome remodeling."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from cellmodel import share, proportional
from runs.contributions.l05_processome import immature, remainder
from runs.contributions.l10_nak import phosphate_c


class Par14Access(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    phospho: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    enter = cycle(rate=encounter * active * phospho,
                  per_cycle=[spend(1, phospho), form(1, free), form(1, pi)], publish_extent=True)
    bind_small = cycle(rate=encounter * free * immature,
                       per_cycle=[spend(1, free), spend(1, immature), form(1, small)])
    bind_large = cycle(rate=encounter * free * remainder,
                       per_cycle=[spend(1, free), spend(1, remainder), form(1, large)])
    leave_small = cycle(rate=release * small,
                        per_cycle=[spend(1, small), form(1, free), form(1, immature)])
    leave_large = cycle(rate=release * large,
                        per_cycle=[spend(1, large), form(1, free), form(1, remainder)])


active = cell.stock(nucleus, "par14_phosphatase_sites", U)
phospho = cell.stock(nucleus, "envelope_par14_ps19", U)
free = cell.stock(nucleus, "nucleolar_par14", U)
small = cell.stock(nucleus, "par14_pre40s", U)
large = cell.stock(nucleus, "par14_pre60s", U)
reaction = Par14Access(
    active=active,
    phospho=phospho,
    free=free,
    small=small,
    large=large,
    immature=immature,
    remainder=remainder,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    phospho: 0 * U,
    free: 0 * U,
    small: 0 * U,
    large: 0 * U,
}
