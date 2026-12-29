"""Q9BXM0. Couple a Schwann cell PRX isoform pulse to DRP2 occupancy.

Human PRX intron 6 retention produces short protein and excision
produces long protein (PMC1235266). Start after translation, without
assuming PRX itself regulates splicing. PMID 26467811 supports L:S
PDZ contact in RSC96 cells. Transfer it conditionally to human.
PMID 11430802 motivates the L:L route. Assume only L:L has access to
the modeled apposition during the pulse, leaving mixed dimer function
unassigned. Do not infer transcript ratios from protein input.

At matched long input, DRP2 and laminin vary short input and compare
DAG1 bridge occupancy. Count two long per L:L, DRP2 pair and bridge,
one of each in mixed, and account for loss only from free monomers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_drp2 import prx, SchwannApposition
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LongPeriaxinPair(Component):
    source = (
        "Borrow DRP2 capture scale, halve for unordered L:L pairs "
        "and assume the same 2 T dwell for both PDZ contacts."
    )
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * single * single,
                 per_cycle=[spend(2, single), form(1, double)], publish_extent=True)
    split = cycle(rate=release * double, per_cycle=[spend(1, double), form(2, single)])


long, short, mixed = states = tuple(cell.stock(cytosol, name, U) for name in (
    "l_periaxin_monomer", "s_periaxin_monomer", "ls_periaxin_dimer",
))
parts: tuple[Component, ...] = (
    LongPeriaxinPair(single=long, double=prx),
    SchwannApposition(receptor=long, matrix=short, bound=mixed).named("mixed_periaxin"),
    Access(pool=prx).named("long_prx_dimer_access"),
    Access(pool=long).named("long_prx_access"),
    Access(pool=short).named("short_prx_access"),
    synthesis(long, 0 * U/T, source="Optional PRX intron 6 excised output."),
    synthesis(short, 0 * U/T, source="Optional PRX intron 6 retained output."),
    degradation(long, 0.1/T, source="Assume 10 T free lifetime for either PRX form."),
    degradation(short, 0.1/T, source="Match free L-PRX lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
