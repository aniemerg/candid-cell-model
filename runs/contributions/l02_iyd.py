"""Cytosol-facing IYD sites return iodide to the CLN7 tracer pool.

Q6PHW0 491149-50 (FMN binding) and 491154-7 (deiodination), IEA.
Restrict to one iodine per monoiodotyrosine, yielding shared L-tyrosine.
PMC5119571 discussion of mammalian work supports indirect reduction.
Use NADPH as net donor via implicit reductase, without assuming direct
IYD binding. Oxidized and reduced holo forms each retain one FMN.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_riboflavin import fmn
from runs.contributions.l08_cln7 import iodide
from runs.contributions.l05_dtd1 import l_tyr
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IodideSalvage(Component):
    source = (
        "One active site per apo equivalent. Assume stable protein during "
        "the pulse and irreversible loading. Use matched 1/(U T) rates "
        "for encounter steps, with one NADPH per iodine released."
    )
    apo: Stock = reads_amount(U)
    flavin: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    iodine: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    reduction = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=loading * apo * flavin,
                 per_cycle=[spend(1, apo), spend(1, flavin), form(1, oxidized)])
    charge = cycle(rate=reduction * donor * oxidized,
                   per_cycle=[move(1, donor, spent), move(1, oxidized, reduced)])
    release = cycle(rate=activity * reduced * client,
                    per_cycle=[move(1, reduced, oxidized), move(1, client, product), form(1, iodine)],
                    publish_extent=True)


apo, oxidized, reduced, client = (
    cell.stock(cytosol, name, U)
    for name in ("iyd_apo", "iyd_fmn", "iyd_fmnh2", "monoiodotyrosine")
)
salvage = IodideSalvage(apo=apo, flavin=fmn, oxidized=oxidized, reduced=reduced, donor=nadph,
                        spent=nadp, client=client, product=l_tyr, iodine=iodide)
parts: tuple[Component, ...] = (salvage,)
# Supply both apo sites and substrate in the optional cohort.
start: dict[Stock, Quantity] = {apo: 0 * U, oxidized: 0 * U, reduced: 0 * U, client: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=reduced).named("bl_l02_iyd_reduced_access"),
)
