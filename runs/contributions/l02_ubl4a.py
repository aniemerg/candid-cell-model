"""P11441, R-HSA-9617596. Replenish the BAG6 bridge used by VAMP2.

PMC4392246 resolves the BAG6:UBL4A interface. Use BAG6 as scaffold
for subsequent GET4 (TRC35) association without imposing obligatory
order on other cohorts. Follow one copy each per functional unit
without excluding higher oligomers. Reuse the assembled units and
released SGTA of l11_bag6. No direct GET4:UBL4A binding required.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_bag6 import client, scaffold, sgta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailBridgeAssembly(Component):
    source = (
        "Assume 1/(U T) encounters like l11_rnf126, reversible "
        "binary with 2 T residence and stable completed bridge as "
        "in l11_bag6. Track one effective SGTA unit per exposed tail."
    )
    bag: Stock = reads_amount(U)
    ubl: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    get4: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assembly = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pair, capacity=limit * pair, grant=proportional)
    associate = cycle(rate=binding * bag * ubl, per_cycle=[move(1, bag, pair), spend(1, ubl)])
    split = cycle(rate=off * pair, per_cycle=[move(1, pair, bag), form(1, ubl)])
    complete = cycle(rate=assembly * pair * get4, per_cycle=[move(1, pair, bridge), spend(1, get4)],
                     publish_extent=True)
    sample = cycle(rate=capture * tail * helper, per_cycle=[move(1, tail, bound), spend(1, helper)],
                   publish_extent=True)


bag, ubl, pair, get4, tail = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_bag6", "free_ubl4a", "bag6_ubl4a", "free_get4", "new_vamp2_tail",
))
parts: tuple[Component, ...] = (
    TailBridgeAssembly(bag=bag, ubl=ubl, pair=pair, get4=get4, bridge=scaffold,
                       tail=tail, helper=sgta, bound=client),
)
# Replace initial bridge by equal subunits and vary available UBL4A.
# Compare free VAMP2 and RNF126 delivery. Count one UBL4A in pair,
# scaffold, VAMP2 bridge and BAG6-bound failed client. Closed pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
