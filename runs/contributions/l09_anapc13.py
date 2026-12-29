"""Q9BS18. PMID 27120157 human APC/C structure and PMID
15060174 TPR assembly. Count one APC13 per pair of CDC23
(APC8) chains in complete APC/C. Supply the existing spare sets
upstream of APC7 and APC16 matching. Omitted TPR contacts are
completed later with CDC16 and CDC27. No new coactivator,
ubiquitin source or enzymatic activity. Compare downstream
CDC20 access at fixed APC16 and CDC23 dimer input.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_anapc16 import partial
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.contributions.l09_spop import Assembly
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Apc13Matching(InhibitorBinding):
    source = (
        "Assume reversible matching with a preformed CDC23 dimer "
        "at 1/(U T) and release over 2 T, borrowing SCF assembly. "
        "Pair represents available inventory, not a purified species."
    )


class Apc13Commitment(Assembly):
    source = (
        "Assume 1 T unit-input commitment as for APC16. Count "
        "matched APC13 and both CDC23 until intact complex loss. "
        "Post-envelope-breakdown pulse as in l09_cdc27."
    )


thirteen, dimer, pair, remainder = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_anapc13", "available_cdc23_dimer", "cdc23_pair_with_apc13",
        "apc_without_apc3_6_7_8_12_13_16",
    )
)
parts: tuple[Component, ...] = (
    Apc13Matching(inhibitor=thirteen, partner=dimer, bound=pair),
    Access(pool=pair).named("apc13_cdc23_access"),
    Apc13Commitment(core=remainder, adaptor=pair, active=partial),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
