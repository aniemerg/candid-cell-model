"""EGF is upstream of the kinase. PMC2573295 Figs 6-7, EGF-stimulated
human cells, support active ERK2 binding strengthened by TPR phosphorylation.
Represent one reporter phosphate among the mapped sites and assume a
dimer per dock. Neither complete phosphorylation nor altered MAD recruitment
is inferred. Count basket TPR continuously as in l08_zc3hc1. These sites
only accumulate in the interphase pulse. Marks persist over this window.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_zc3hc1 import anchor, primed, extended
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_dusp1 import marked
from runs.nuclear_inventory import cell, nucleus


class BasketErkDock(Component):
    source = (
        "Assume one T marking at unit active ERK2 and ATP with fast pore "
        "exchange. Resolve only phosphorylation-enhanced retention. Assume "
        "one T capture at unit kinase and 2 T residence as for DUSP5. "
        "Bound ERK is temporarily inaccessible to soluble phosphatases."
    )
    primary: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marking = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    _available = primary + primed + 2 * extended - phosphorylated - bound
    modify = cycle(rate=marking * kinase * atp * _available,
                   per_cycle=[move(1, atp, adp), form(1, phosphorylated)], publish_extent=True)
    bind = cycle(rate=capture * kinase * kinase * phosphorylated,
                 per_cycle=[move(1, phosphorylated, bound), spend(2, kinase)], publish_extent=True)
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, phosphorylated), form(2, kinase)])


phosphorylated = cell.stock(nucleus, "basket_phospho_tpr_sites", U)
bound = cell.stock(nucleus, "basket_phospho_tpr_erk2_pair", U)
parts: tuple[Component, ...] = (
    BasketErkDock(primary=anchor, primed=primed, extended=extended, kinase=marked,
                  atp=atp_c, adp=adp_c, phosphorylated=phosphorylated, bound=bound),
)
# Vary linker at fixed primary and mobile TPR. Compare DUSP5 capture.
# Add twice bound to ERK totals. Free plus bound marks equal ATP spent.
start: dict[Stock, Quantity] = {phosphorylated: 0 * U, bound: 0 * U}
