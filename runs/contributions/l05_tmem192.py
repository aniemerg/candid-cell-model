"""Q8IY95 GO:0005765 and GO:0042803. PMID 21143193 supports
late-endosomal targeting via dileucine signals and disulfide-linked
homodimers. AP-3 mediates endosome-to-lysosome sorting (PMC11670113).
Direct assignment of this client to AP-3 is a conditional hypothesis.
Supply only the fraction considered accessible to this route. No
basal TMEM192 load or obligatory dependence on dimerization assumed.

Reuse the ZnT2 coat timing, 1 T at unit amounts. Follow pairing after
arrival as a separate 1 T step at unit monomer. This order is assumed.
Count two chains per dimer, one AP-3 slot per coated chain and the
same finite free sites in both delivery routes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l11_ap3 import Ap3Sorting, sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LysosomalPairing(Component):
    source = "PMID 21143193. Assume stable pairs and 2/T limit on AP-3 reuse."
    available: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)
    association = parameter(0.5 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=association * single * single,
        per_cycle=[spend(2, single), form(1, paired)], publish_extent=True,
    )


precursor = cell.stock(cytosol, "ap3_accessible_tmem192", U)
occupied = cell.stock(cytosol, "ap3_occupied_tmem192", U)
single = cell.stock(lysosome, "tmem192_monomer", U)
paired = cell.stock(lysosome, "tmem192_dimer", U)
delivery = Ap3Sorting(
    sites=sites, precursor=precursor, occupied=occupied, delivered=single,
).named("sort_tmem192")
pairing = LysosomalPairing(available=sites, single=single, paired=paired)
parts: tuple[Component, ...] = (delivery, pairing)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, occupied, single, paired)}
