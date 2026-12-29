"""AP-2 release feeds the Rab5-positive membrane cohort used by MCC.

Supply an optional pulse of AP-2-bearing endocytic patches. Each supplies
one membrane unit to the early, peripheral and central endosome balance.
Count docked once with AP-2, Rab5-GDP and GAPVD1. After delivery Rab5-GTP
is implicit in early as in l08_mcc, with its later fate unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_phax import pp2a
from runs.contributions.l08_mcc import early
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdaptorRelease(Component):
    source = (
        "Reactome R-HSA-8871194 and PMC2575790 porcine brain vesicles "
        "with human cell cytosol. Alpha-adaptin recruits hRME-6 and "
        "displaces AAK1. Assume one GEF and one Rab5-GDP per pT156 "
        "AP-2 patch. Lump exchange, PP2A-B55 action on "
        "one mu2 phosphate and early endosome fusion. Assume independent "
        "clathrin release complete by fusion. Match MCC 1 T unit-input "
        "encounters, 2 T spontaneous residence. Water implicit."
    )
    coated: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * coated * gef * rab,
                 per_cycle=[move(1, coated, docked), spend(1, gef), spend(1, rab)])
    leave = cycle(rate=release * docked,
                  per_cycle=[move(1, docked, coated), form(1, gef), form(1, rab)])
    uncoat = cycle(rate=turnover * docked * donor * phosphatase * 2 / (1 * U + phosphatase),
                   per_cycle=[move(1, docked, target), move(1, donor, displaced),
                              form(1, pi), form(1, free), form(1, gef)], publish_extent=True)


coated, gef, rab, docked, free = (
    cell.stock(cytosol, name, U) for name in
    ("pt156_ap2_vesicles", "free_gapvd1", "rab5a_gdp", "ap2_gapvd1_rab5a_gdp", "available_ap2")
)
route = AdaptorRelease(coated=coated, gef=gef, rab=rab, docked=docked, donor=gtp,
                       displaced=gdp, phosphatase=pp2a, pi=phosphate_c, free=free, target=early)
supply = synthesis(gef, 0.05 * U / T, source="Assume replenishment at MCC supply scale.")
loss = degradation(gef, 0.1 / T, source="Borrow MCC 10 T lifetime for free GAPVD1.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {coated: 0 * U, gef: 0.5 * U, rab: 1 * U, docked: 0 * U, free: 0 * U}
