"""PMID 27697862 human cell proteomics and export assays.
Export a finite nuclear PDCD2L cohort via CRM1. Select association
with extraribosomal PRMT3-RPS2 before the first methyl transfer.
Retain catalysis while associated. Assume RPS2 cannot escape the
ternary state directly. Count PDCD2L through transit and both ternary
states. Do not assign PDCD2L to the separate nascent PDCD2 route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_mitf_exit import MitfExit, pore
from runs.contributions.l09_prmt3 import bound, active, product, sam, sah, route
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class EscortBinding(InhibitorBinding):
    source = (
        "Assume one cytosolic PDCD2L per bound PRMT3-RPS2 pair, "
        "1 T recruitment at unit partner and 2 T pre-transfer residence."
    )


class EscortTransfer(Component):
    source = (
        "Keep l09_prmt3 saturation and transfer scales, 3.4 U SAM "
        "midpoint and 1/T limiting rate. Return enzyme and escort "
        "together with dimethylated RPS2, one SAH per transfer."
    )
    complexed: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    _effective = route.turnover * donor / (route.half_sam + donor)
    first = cycle(rate=_effective * complexed,
                  per_cycle=[move(1, complexed, mono), move(1, donor, spent)])
    second = cycle(rate=_effective * mono,
                   per_cycle=[move(1, mono, modified), move(1, donor, spent),
                              form(1, enzyme), form(1, escort)], publish_extent=True)


nuclear = cell.stock(nucleus, "available_pdcd2l", U)
exit_set = cell.stock(nucleus, "xpo1_ran_pdcd2l", U)
arrived, escort, ternary, mono = (
    cell.stock(cytosol, name, U) for name in (
        "xpo1_ran_pdcd2l", "available_pdcd2l", "pdcd2l_prmt3_rps2", "pdcd2l_prmt3_rps2_mma",
    )
)
parts: tuple[Component, ...] = (
    MitfExit(bound=exit_set, cargo=nuclear, receptor=pore.xpo1, ran=pore.ran_gtp,
             arrived=arrived, ranbp2=pore.ranbp2, stripped=pore.stripped,
             outside=escort).named("pdcd2l_exit"),
    Access(pool=exit_set).named("pdcd2l_exit_access"),
    EscortBinding(inhibitor=escort, partner=bound, bound=ternary),
    Access(pool=ternary).named("pdcd2l_prmt3_access"),
    EscortTransfer(complexed=ternary, mono=mono, enzyme=active, escort=escort,
                   modified=product, donor=sam, spent=sah),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (nuclear, exit_set, arrived, escort, ternary, mono)
}
