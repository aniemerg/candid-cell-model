"""P10915 HAPLN1, continued. Link protein on versican as well as aggrecan.

l02_acan already makes the aggrecan, hyaluronan and link ternary
unit of R-HSA-2318623 and l02_hapln1_supply makes the protein.
PMID 12888576 (recombinant versican G1 domains): versican binds
both hyaluronan and link protein through its G1 domain, with the
link protein strengthening the aggregate. PMID 12663660 places the
four link protein genes beside the four lectican genes. No affinity
is mapped to U.

Physical step: free versican V1 takes one ten-disaccharide
hyaluronan footprint, then one HAPLN1, on the same rules as
aggrecan. The second mechanism is the shared link protein. Versican
aggregates draw on the HAPLN1 that stabilizes aggrecan, so a
versican-rich matrix leaves aggrecan in the short-lived binary
state, and it also takes hyaluronan repeats from HAS1 output.

Bound versican is outside the ADAMTS1 and ADAMTS9 routes of
l02_adamts1, which act on free V1 only. In tissue bound versican is
cut too, so cleavage is understated while aggregates are present.
Count ten repeats and one versican in each bound unit, and one
link protein in each ternary unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_has1 import repeats
from runs.contributions.l02_acan import hapln1
from runs.contributions.l02_adamts1 import v1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VersicanAggregate(Component):
    source = (
        "Borrow the aggrecan numbers of l02_acan: 1/(U T) capture "
        "per footprint and per protein, 2 T binary residence and "
        "10 T link retention, hyaluronan first and link loss before "
        "dissociation. The hyaluronan sharing policy stays with "
        "l02_acan. Versican-specific constants are not set."
    )
    ha: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    link: Stock = reads_amount(U)
    binary: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    unlink = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=capture * core * ha / 10,
                 per_cycle=[move(1, core, binary), spend(10, ha)], publish_extent=True)
    detach = cycle(rate=release * binary, per_cycle=[move(1, binary, core), form(10, ha)])
    stabilize = cycle(rate=capture * binary * link,
                      per_cycle=[move(1, binary, ternary), spend(1, link)], publish_extent=True)
    loosen = cycle(rate=unlink * ternary, per_cycle=[move(1, ternary, binary), form(1, link)])


bound, retained = states = tuple(cell.stock(cytosol, "matrix_" + label, U)
                                 for label in ("versican_v1_ha", "versican_v1_ha_hapln1"))
parts: tuple[Component, ...] = (
    Access(pool=bound).named("l02_versican_ha_access"),
    VersicanAggregate(ha=repeats, core=v1, link=hapln1, binary=bound,
                      ternary=retained).named("l02_versican_ha_hapln1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
