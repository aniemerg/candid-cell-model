"""R-HSA-1855230. Follow Ins(1,3,4,5,6)P5 through 5-PP-IP4.
Compare DIPP1 return of IP5 to IPPK and subsequent IP6 formation
at fixed initial pentakisphosphate. Count five, six and seven
phosphates on successive inositols. The bisdiphosphate here lacks
the 2-phosphate of 1,5-IP8 and does not enter its XPR1 signal pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_ippk import ip5, reaction
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nuclear_ip8 import five, atp_c, adp_c
from runs.contributions.l11_nudt3 import substrate
from runs.nuclear_inventory import cell, nucleus


class PentakisphosphateBranch(Component):
    source = (
        "PMID 18355727 mammalian IP6K products from IP5 in vitro. "
        "Select IP6K2 and Reactome 1,5 assignment conditionally amid "
        "multiple possible products. Assume rapid pore exchange and "
        "restrict shared DIPP1 substrate to 5-PP-IP4 in this pulse. "
        "Borrow IPPK eligible fraction, 1/T unit-input first step "
        "and l12_ip6k2 minor extension scale 0.1/T. Low combined "
        "occupancy only. Retain final product pending specific clearance."
    )
    kinase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    first = parameter(1 / (U * U * T), nonnegative=True)
    second = parameter(0.1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=first * kinase * atp * reaction.accessible * precursor,
                  per_cycle=[move(1, precursor, intermediate), move(1, atp, adp)])
    extend = cycle(rate=second * kinase * atp * intermediate,
                   per_cycle=[move(1, intermediate, product), move(1, atp, adp)], publish_extent=True)


product = cell.stock(nucleus, "one_five_bisdiphosphoinositol_trisphosphate", U)
parts: tuple[Component, ...] = (
    Access(pool=ip5).named("ippk_pentakisphosphate_access"),
    Access(pool=substrate).named("dipp1_ppip4_access"),
    PentakisphosphateBranch(kinase=five, precursor=ip5, intermediate=substrate,
                            product=product, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {product: 0 * U}
