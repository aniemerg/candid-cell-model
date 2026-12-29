"""R-HSA-8848975, PMIDs 16179349 and 10913193. Resolve Y435,
Y440 and Y443 as a count of sites, with no order assigned. Assume
processive transfer after initial commitment, with rapid ATP/ADP
exchange and release at the third transfer. For this short pulse
assume the triply modified state no longer contributes to the
RNA-competent pool. Phosphatase return unresolved.

At fixed PTK6 and CD44 input compare low and unit ATP for free
Sam68 and v5 selection. One PTK6 retained until release. Count
one, two and three phosphate groups on the successive forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l04_sam68 as substrate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus


class Sam68Phosphorylation(Component):
    source = "Assume 1 T per transfer at unit ATP, matching adhesion PTK6 unit rates."
    initial: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    final: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=transfer * initial * atp,
                  per_cycle=[move(1, initial, first), move(1, atp, adp)])
    extend = cycle(rate=transfer * first * atp,
                   per_cycle=[move(1, first, second), move(1, atp, adp)])
    finish = cycle(rate=transfer * second * atp,
                   per_cycle=[move(1, second, final), move(1, atp, adp), form(1, kinase)],
                   publish_extent=True)


first, second, marked = (
    cell.stock(nucleus, name, U) for name in ("ptk6_sam68_py1", "ptk6_sam68_py2", "sam68_py3")
)
parts: tuple[Component, ...] = (
    Access(pool=substrate.docked).named("ptk6_sam68_access"),
    Sam68Phosphorylation(initial=substrate.docked, first=first, second=second, final=marked,
                         kinase=substrate.kinase, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (first, second, marked)}
