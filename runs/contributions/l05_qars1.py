"""P47897 PMID 11096076 reports glutamine-dependent QARS1
association and ASK1 inhibition in human cells. Apply to the
existing cytosolic ASK1 cycle. Assume a single effective QARS1
per phosphorylated ASK1 and rapid glutamine sensing without net
amino acid loss. Assume bound QARS1 unavailable for charging.
Preserve DUSP12 access so inhibition does not protect the mark.

At equal ASK1 and tRNA pulses compare the ATP-consuming restore
step and glutaminylation with binding enabled and disabled. Count
held as both QARS1 and phosphorylated ASK1, including the bound
reset with basal hydrolysis in phosphate output.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l08_dusp12 as ask
from runs.contributions.l05_snat1 import qars1, glutamine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ask1Inhibition(Component):
    source = (
        "Assume 1 U midpoint and 1/(U T) maximal association. "
        "Match release to the 2 T reset scale at unit DUSP12."
    )
    ligase: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * ligase * kinase * amino / (1 * U + amino),
                 per_cycle=[move(1, kinase, held), spend(1, ligase)])
    release = cycle(rate=off * held, per_cycle=[move(1, held, kinase), form(1, ligase)])
    reset = cycle(rate=ask.route.hydrolysis * phosphatase * held,
                  per_cycle=[move(1, held, inactive), form(1, ligase), form(1, pi)], publish_extent=True)


held = cell.stock(cytosol, "qars1_phosphorylated_ask1", U)
parts: tuple[Component, ...] = (
    Ask1Inhibition(ligase=qars1, amino=glutamine, kinase=ask.active, held=held,
                   inactive=ask.inactive, phosphatase=ask.enzyme, pi=ask.phosphate_c),
    Access(pool=qars1).named("qars1_access"),
    Access(pool=ask.active).named("ask1_access"),
    Access(pool=held).named("qars1_ask1_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
