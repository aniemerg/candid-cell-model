"""Optional SYT12-bearing vesicles feed the common post-fusion cis pool.
Compare NSF load and VAMP2 retrieval at low calcium with fixed terminal
SNARE sets. Track one SYT12 through both vesicle and surface states.
The separate SYT1 rule retains its calcium dependence.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_pkig import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_ston2 import cis
from runs.contributions.l11_zdhhc17 import assembled
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpontaneousFusion(Component):
    source = (
        "PMID 17190793 cultured neurons, S97-dependent roughly threefold "
        "increase in spontaneous release upon SYT12 expression. PMID "
        "23739973 mouse synapses, calcium-independent SYT12 and PKA "
        "marking. Select shared catalytic alpha, no evidence requiring "
        "PRKACG. Approximate expression comparison by a threefold "
        "hazard ratio for marked versus plain sensor. Assume independent "
        "SYT1 cohort, unit-input PKA transfer and spontaneous encounter "
        "5% of maximal SYT1 rate. One representative sensor and SNARE "
        "set per event. Stop before SYT12 retrieval and dephosphorylation."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    exposed_p: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    basal = parameter(0.05 / (U * T), nonnegative=True)
    factor = parameter(3, nonnegative=True)
    mark = cycle(rate=transfer * kinase * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)])
    fuse = cycle(rate=basal * plain * ready, per_cycle=[move(1, plain, exposed), move(1, ready, spent)],
                 publish_extent=True)
    enhanced = cycle(rate=factor * basal * marked * ready,
                     per_cycle=[move(1, marked, exposed_p), move(1, ready, spent)], publish_extent=True)


plain, marked, exposed, exposed_p = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "vesicular_syt12", "vesicular_syt12_ps97", "surface_syt12", "surface_syt12_ps97",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=plain).named("syt12_mark_or_fuse"),
    Access(pool=assembled).named("terminal_snare_availability"),
    SpontaneousFusion(kinase=active, plain=plain, marked=marked, exposed=exposed,
                      exposed_p=exposed_p, ready=assembled, spent=cis, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
