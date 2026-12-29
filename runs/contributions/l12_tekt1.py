"""Q969V4, PMID 36191189. Leung et al., Cell 2023, Structural
specializations of the sperm tail, Fig 3C: a loosely associated TEKT1
homologue accompanies a tighter TEKT2/4 pair in sea urchin doublets.
Use a local ribbon contact in human motile cilia. Leave the larger
bundle composition and motility effects unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tekt2 import paired
from runs.nuclear_inventory import cell


class RibbonRetention(Component):
    source = (
        "Assume one TEKT1 contact per occupied pair equivalent, "
        "with TEKT1 release preceding pair exchange. Choose a 2 T "
        "residence versus 10 T pair residence and a 1 T encounter "
        "at unit partners. Geometry and relative times are provisional."
    )
    pair: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    bundle: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=capture * pair * one,
                 per_cycle=[move(1, pair, bundle), spend(1, one)], publish_extent=True)
    leave = cycle(rate=release * bundle,
                  per_cycle=[move(1, bundle, pair), form(1, one)])


one = cell.stock(cilium, "free_tekt1", U)
bundle = cell.stock(cilium, "ribbon_tekt1_tekt2_tekt4", U)
parts: tuple[Component, ...] = (
    Access(pool=paired).named("tektin_pair_access"),
    RibbonRetention(pair=paired, one=one, bundle=bundle),
)
# Vary TEKT1 and follow return of TEKT2 and TEKT4 to free pools.
# Add bundle to each tektin balance, paired only to TEKT2 and TEKT4.
start: dict[Stock, Quantity] = {one: 0 * U, bundle: 0 * U}
