"""Compare HP1 alpha and beta occupancy after a chromosomal Aurora C
pulse. Count the dual mark once toward trimethylated H3 and once toward
ATP-derived phosphate. Retain K9 methyl groups throughout this interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_setdb2 import me3
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AuroraHistoneSwitch(Component):
    source = (
        "Q9UQB9 RHEA:17989. PMID 15316025, human Aurora C with INCENP "
        "phosphorylates H3 in mammalian cells. PMID 16222244 establishes "
        "the S10-dependent loss of HP1 binding for Aurora B. Test the "
        "same substrate context for active Aurora C as an optional "
        "paralog extrapolation. Restrict to exposed tails after reader "
        "release. Assume phosphate persists through the pulse and ATP "
        "equilibrates rapidly. Assume turnover equals the HP1 association "
        "hazard at unit ATP, reader and kinase amounts."
    )
    kinase: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * tail * donor,
                 per_cycle=[move(1, tail, dual), move(1, donor, spent)], publish_extent=True)


active = cell.stock(nucleus, "active_aurkc_incenp", U)
dual = cell.stock(nucleus, "h3k9_me3_s10ph", U)
parts: tuple[Component, ...] = (
    AuroraHistoneSwitch(kinase=active, tail=me3, dual=dual, donor=atp_c, spent=adp_c),
    Access(pool=active).named("active_aurkc_incenp_access"),
    synthesis(active, 0 * U / T, source="No ongoing Aurora C complex delivery in the reference cell."),
    degradation(active, 0.05 / T, source="Borrow SETDB2 20 T complex lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, dual: 0 * U}
