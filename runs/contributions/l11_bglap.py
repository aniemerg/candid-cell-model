"""Conditional osteoblast pulse. Compare collagen XIII shedding at equal
FURIN with added gamma-carboxylated pro-osteocalcin. Include held in both
protease and osteocalcin totals. Released propeptide counts cuts only.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProOsteocalcin(Component):
    source = (
        "R-HSA-6807229. Assume soluble pro-BGLAP travels as bulk cargo "
        "in a shared COPII slot. PMID 28972540 mouse osteoblasts, FURIN "
        "cleaves pro-osteocalcin independently of carboxylation. Select "
        "already carboxylated input, allow uncleaved secretion. Assume "
        "1:1 committed cleavage, buffered water, 1 T processing and "
        "2 T constitutive exit for both forms. Borrow COL13A1 encounter "
        "and access rates. Stop before mineral binding."
    )
    pro: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pro, capacity=limit * pro, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    cut = parameter(1 / T, nonnegative=True)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * pro, per_cycle=[move(1, pro, held), spend(1, enzyme)])
    process = cycle(rate=cut * held, per_cycle=[move(1, held, mature), form(1, fragment), form(1, enzyme)],
                    publish_extent=True)
    bypass = flow(source=pro, target=intact, rate=exit_rate * pro, publish_total=True)
    release = flow(source=mature, target=secreted, rate=exit_rate * mature, publish_total=True)


er, loaded, outbound, golgi, held, mature, fragment, intact, secreted = states = tuple(
    cell.stock(cytosol, "gla_bglap_" + label, U) for label in (
        "er_pro", "copii", "outbound", "golgi_pro", "furin_bound", "mature", "propeptide",
        "outside_pro", "outside_mature",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("gla_bglap_exit"),
    ProOsteocalcin(pro=golgi, enzyme=furin, held=held, mature=mature, fragment=fragment,
                   intact=intact, secreted=secreted),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
