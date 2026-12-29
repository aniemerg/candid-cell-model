"""P61587. RND3-dependent antagonism of membrane RhoA.

Despite the generic GTPase entry, PMID 12842009 Fig 5 reports Rnd3
lacks intrinsic hydrolysis and approximately doubles purified p190A
and p190B activity toward RhoA-GTP. Transfer the fold effect to
p190A (ARHGAP35). Only RhoA changes nucleotide state. Compare DIAPH1
growth and ROCK2 activity at fixed total GAP with variable RND3.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_arhgap18 import signal, membrane, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class P190Activation(Component):
    source = (
        "Assume access at the cytosolic membrane face, one GTP-bound "
        "RND3 per p190A equivalent, 1 T capture at unit input and 2 T "
        "residence. Set stimulated clearance per U equal to ARHGAP18. "
        "Water implicit. Bound GAP is protected from turnover."
    )
    rnd: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(gap, capacity=ceiling * gap, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * gap * rnd,
                 per_cycle=[move(1, gap, complexed), spend(1, rnd)])
    detach = cycle(rate=release * complexed,
                   per_cycle=[move(1, complexed, gap), form(1, rnd)])
    reset = cycle(rate=basal * (gap + 2 * complexed) * active,
                  per_cycle=[move(1, active, resting), form(1, pi)], publish_extent=True)


rnd = cell.stock(cytosol, "membrane_rnd3_gtp", U)
gap = cell.stock(cytosol, "available_arhgap35", U)
complexed = cell.stock(cytosol, "rnd3_gtp_arhgap35", U)
route = P190Activation(rnd=rnd, gap=gap, complexed=complexed, active=signal,
                       resting=membrane, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(gap, 0 * U / T, source="Optional p190A pulse with membrane RhoA."),
    degradation(gap, 0.1 / T, source="Borrow ARHGAP18 lifetime for free p190A."),
)
# Count complexed in both RND3 and p190A totals. One Pi per RhoA reset.
start: dict[Stock, Quantity] = {rnd: 0 * U, gap: 0 * U, complexed: 0 * U}
