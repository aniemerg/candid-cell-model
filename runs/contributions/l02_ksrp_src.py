"""PMID 11003644 c-src N1 downstream control RNA binding assays.
nPTB favors KSRP and hnRNP H recruitment on RNA. Resolve a KSRP
cohort alongside the permissive route in l04_ptbp2_src. Require
nPTB occupancy for this enhanced recruitment only. No direct binary
interaction assigned. Use a closed nuclear pool separate from the
cytosolic ARE and Dicer cohort (doi:10.1038/nsmb.1558).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_ptbp2_src import ptbp2, held, src, CapPartner, Access
from runs.nuclear_inventory import cell, nucleus


class SrcEnhancerCompletion(Component):
    source = (
        "Borrow PTBP2-assisted H:F recruitment at 2/(U T). Assume "
        "KSRP delays skipping until it dissociates or H:F commits. "
        "Return both helpers intact at commitment."
    )
    complexed: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    ptb: Stock = reads_amount(U)
    ksrp: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    commit = cycle(rate=capture * complexed * pair,
                   per_cycle=[move(1, complexed, committed), spend(1, pair),
                              form(1, ptb), form(1, ksrp)], publish_extent=True)


available = cell.stock(nucleus, "nuclear_ksrp_src_available", U)
occupied = cell.stock(nucleus, "ptbp2_src_n1_ksrp", U)
parts: tuple[Component, ...] = (
    Access(pool=occupied, ceiling=4 / T).named("ksrp_n1_resolution"),
    CapPartner(cap=held, partner=available, occupied=occupied,
               association=1 / (U * T)).named("ksrp_n1_encounter"),
    SrcEnhancerCompletion(complexed=occupied, pair=src.pair, committed=src.bound,
                          ptb=ptbp2, ksrp=available),
)
# Compare DLG4 precursor capture while varying KSRP. Each occupied
# state holds one SRC precursor, one PTBP2 and one nuclear KSRP.
start: dict[Stock, Quantity] = {available: 0 * U, occupied: 0 * U}
