"""P61927 human eL37, PMID 23636399 and 32669547. UniProt assigns
zinc binding by similarity. Assume one zinc per C4 site and reversible
nuclear loading as for eS27. Use selected eL31/uL15 particles awaiting
eL37 before GTPBP4 entry. Timing and metal dependence are hypotheses.

Move equal amounts of joint particle to waiting in both arms. Compare
eS27 incorporation and GTPBP4 uptake across eL37 supplies at fixed
nuclear zinc. Include waiting in RNA and eL31/uL15 counts. Count one
zinc per loaded protein and one retained per incorporation extent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, reads_amount, spend
from runs.contributions import l06_rps27 as small
from runs.contributions.l06_gtpbp4 import particle
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class El37Assembly(Component):
    source = "Borrow eS27 4/(U T) encounters and 0.5/T dissociation with shared 2/T zinc access."
    apo: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    load = cycle(rate=small.parts[0].binding * apo * zinc,
                 per_cycle=[move(1, apo, loaded), spend(1, zinc)])
    escape = cycle(rate=small.parts[0].off * loaded,
                   per_cycle=[move(1, loaded, apo), form(1, zinc)])
    assemble = cycle(rate=small.parts[0].binding * loaded * waiting,
                     per_cycle=[move(1, waiting, ready), spend(1, loaded)], publish_extent=True)


apo = cell.stock(nucleus, "apo_rpl37", U)
loaded = cell.stock(nucleus, "zinc_rpl37", U)
waiting = cell.stock(nucleus, "el31_ul15_lacking_rpl37", U)
parts: tuple[Component, ...] = (
    El37Assembly(apo=apo, zinc=small.exchangeable, loaded=loaded, waiting=waiting, ready=particle),
    Access(pool=apo).named("rpl37_access"),
    synthesis(apo, 0 * U / T, source="Optional nuclear eL37 delivery."),
    degradation(apo, 0.05 / T, source="Match free eS27 lifetime without converting hepatocyte hours."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (apo, loaded, waiting)}
