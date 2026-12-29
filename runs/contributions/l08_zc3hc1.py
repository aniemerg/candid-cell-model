"""Optional interphase nuclear basket contribution to the checkpoint.

PMIDs 34440706 and 35609216 support ZC3HC1-dependent recruitment of
additional TPR to anchored TPR. PMID 24581499 supports premitotic
MAD1:MAD2-dependent CDC20 inhibition at nuclear pores. Hypothesize
the added TPR fraction supplies extra template docking opportunities.
Measure only this increment, with no claim of obligatory ZC3HC1
dependence of the whole checkpoint. Keep the KMN pulse absent here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_mad1l1 import cdc20, substrate
from runs.contributions.l08_mad2l1 import pair
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class BasketCheckpoint(Component):
    source = (
        "Assume one effective linker per primary site and one additional "
        "TPR unit recruited. Stable assemblies over this interval. Use "
        "1 T for each capture at unit inputs and the KMN template rate "
        "with half occupancy at 1 U recruited TPR. Assume sparse template "
        "binding and rapid accessibility of cytosolic substrate at pores."
    )
    anchor: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    mad: Stock = reads_amount(U)
    cdc: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    priming = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    conversion = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=priming * anchor * linker,
                  per_cycle=[move(1, anchor, primed), spend(1, linker)])
    extend = cycle(rate=recruitment * primed * mobile,
                   per_cycle=[move(1, primed, extended), spend(1, mobile)])
    close = cycle(rate=conversion * template * extended / (1 * U + extended) * mad * cdc,
                  per_cycle=[move(1, mad, product), spend(1, cdc)], publish_extent=True)


anchor, linker, primed, mobile, extended, template = (
    cell.stock(nucleus, name, U) for name in
    ("basket_tpr_primary", "zc3hc1", "basket_tpr_zc3hc1", "mobile_tpr",
     "basket_tpr_interlinked", "basket_competent_mad1_mad2")
)
route = BasketCheckpoint(anchor=anchor, linker=linker, primed=primed, mobile=mobile,
                         extended=extended, template=template, mad=substrate, cdc=cdc20, product=pair)
supply = synthesis(template, 0 * U / T, source="Supply a finite premitotic template pulse.")
loss = degradation(template, 0.1 / T, source="Borrow kinetochore template lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
# Vary linker at equal sites, template and substrates. Count two TPR
# units per extended site and one each in primary, primed and mobile.
start: dict[Stock, Quantity] = {s: 0 * U for s in (anchor, linker, primed, mobile, extended, template)}
