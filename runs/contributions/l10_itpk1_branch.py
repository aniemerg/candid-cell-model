"""MAR06566. At equal ITPKB supply compare ATP use and IP6 delivery.
INPP5A liberates one Pi per cut. Restoring position 5 costs one ATP
and returns the original tetrakisphosphate. Position 6 instead feeds
IPMK and then IPPK. Each phosphorylation retains the inositol ring.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_ipmk import enzyme
from runs.contributions.l05_bdkrb2 import ip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_inpp5a import active
from runs.contributions.l10_itpk1 import itpk1, five
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_itpkb import ip4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InositolIsomerRouting(Component):
    source = (
        "Q14642 INPP5A, Q13572 RHEA:13254 and PMC2244811 ITPK1. "
        "PMID 15531582 supports the human 1346 route to IP6. Assume "
        "80% position 6, dilute unit kinase rates as in l10_itpk1, "
        "rapid pore exchange for nuclear IPMK and buffered Mg and H+. "
        "Use unoccupied INPP5A after 145 substrate (1.2 U scale), "
        "borrowing its 1/T turnover and midpoint for 1345."
    )
    phosphatase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    ipmk: Stock = reads_amount(U)
    competing: Stock = reads_amount(U)
    source_four: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    other_four: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    fraction = parameter(0.8, within=(0, 1))
    _available = phosphatase * (1.2 * U) / (1.2 * U + competing)
    _transfer = activity * kinase * three * atp
    remove = cycle(rate=turnover * _available * source_four / (1.2 * U + source_four),
                   per_cycle=[move(1, source_four, three), form(1, pi)], publish_extent=True)
    restore = cycle(rate=(1 - fraction) * _transfer,
                    per_cycle=[move(1, three, source_four), move(1, atp, adp)], publish_extent=True)
    redirect = cycle(rate=fraction * _transfer,
                     per_cycle=[move(1, three, other_four), move(1, atp, adp)], publish_extent=True)
    add_five = cycle(rate=activity * ipmk * other_four * atp,
                     per_cycle=[move(1, other_four, five), move(1, atp, adp)], publish_extent=True)


three = cell.stock(cytosol, "inositol_134_trisphosphate", U)
other = cell.stock(cytosol, "inositol_1346_tetrakisphosphate", U)
route = InositolIsomerRouting(phosphatase=active, kinase=itpk1, ipmk=enzyme, competing=ip3,
                              source_four=ip4, three=three, other_four=other, five=five,
                              atp=atp_c, adp=adp_c, pi=phosphate_c)
# IPMK here and the ITPK1 reverse transfer in l10_itpk1_return both draw on 1346.
parts: tuple[Component, ...] = (route, Access(pool=ip4).named("inositol_1345_access"),
                                Access(pool=three).named("inositol_134_access"),
                                Access(pool=other).named("inositol_1346_access"))
start: dict[Stock, Quantity] = {three: 0 * U, other: 0 * U}
