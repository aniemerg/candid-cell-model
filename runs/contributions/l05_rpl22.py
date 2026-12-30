"""Alternative eL22 occupancy on processed human pre-60S sets.

P35268, PMID 23636399 and 32669547 support RPL22. Mouse evidence
PMID 23990801 supports RPL22L1 incorporation. Transfer the alternative
position to a human scenario, without inferring feedback strength.
Treat 28S loading before eL13 accounting as a bookkeeping order.

At matched eL13 supply and limiting RPL22 compare optional RPL22L1
input. Count one RNA per loaded set. The two loading extents give
separate chain retention even after entry into the common particle.
Explicit occupancy competes with existing implicit eL22 assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l05_rpl13 as next_step
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class El22Choice(Component):
    source = "Assume equal encounter rates for paralogs at the uL15 incorporation scale."
    canonical: Stock = reads_amount(U)
    alternate: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    filled: Stock = reads_amount(U)
    el13: Stock = reads_amount(U)
    downstream: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    usual = cycle(rate=binding * canonical * rna,
                  per_cycle=[move(1, rna, filled), spend(1, canonical)], publish_extent=True)
    replacement = cycle(rate=binding * alternate * rna,
                        per_cycle=[move(1, rna, filled), spend(1, alternate)], publish_extent=True)
    onward = cycle(rate=binding * el13 * filled,
                   per_cycle=[move(1, filled, downstream), spend(1, el13)], publish_extent=True)


canonical, alternate, filled = (cell.stock(nucleus, name, U) for name in (
    "nuclear_rpl22", "nuclear_rpl22l1", "el22_processed_rna",
))
parts: tuple[Component, ...] = (
    El22Choice(canonical=canonical, alternate=alternate, rna=next_step.rix.processed, filled=filled,
               el13=next_step.nuclear, downstream=next_step.loaded),
    Access(pool=next_step.nuclear).named("nuclear_el13_access"),
    *(rule for stock, label in ((canonical, "rpl22"), (alternate, "rpl22l1")) for rule in (
        Access(pool=stock).named(label + "_access"),
        synthesis(stock, 0 * U / T, source="Optional supply including import."),
        degradation(stock, 0.1 / T, source="Borrow eS6 orphan lifetime without mapping hepatocyte hours."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (canonical, alternate, filled)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_rpl22 = measured_lifetime("RPL22", canonical)
parts = life_rpl22.renew(parts)
start.update(life_rpl22.start)
