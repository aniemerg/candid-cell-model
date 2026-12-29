"""PMID 40393801. Nascent RNA measurements support Restrictor
slowing elongation and thereby favoring termination by other factors.
Transfer direction only to a human noncoding cohort without splice
site protection. Begin with already capped CBCA-bound nascent RNA.
Polymerase and termination machinery are buffered in this pulse.
Do not apply to existing mature message or preterminated inputs.

Compare matched nascent RNA at two free ZC3H4 amounts. Follow
long product, NEXT engagement and cap processing. Both early exits
feed existing disposal states, carrying any recruited Restrictor.
Each long RNA retains CBC and SRRT over this interval. Count one
WDR82 and ZC3H4 per delayed, restricted, tethered and docked unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_zc3h4 as z
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class NascentRestriction(Component):
    source = (
        "Assume equal basal 1 T competing waits and a fourfold longer "
        "elongation wait during occupancy. Borrow post-termination "
        "recruitment scale and assume stable binding until branch exit."
    )
    early: Stock = reads_amount(U)
    delayed: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    elongate = parameter(1 / T, nonnegative=True)
    relative = parameter(0.25, within=(0, 1))
    terminate = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * early * factor * partner,
                 per_cycle=[move(1, early, delayed), spend(1, factor), spend(1, partner)])
    basal = flow(source=early, target=extended, rate=elongate * early)
    escape = cycle(rate=relative * elongate * delayed,
                   per_cycle=[move(1, delayed, extended), form(1, factor), form(1, partner)])
    release = flow(source=early, target=short, rate=terminate * early, publish_total=True)
    handoff = flow(source=delayed, target=held, rate=terminate * delayed, publish_total=True)


early, delayed, extended = states = tuple(cell.stock(nucleus, k, U) for k in (
    "nascent_cbca_ncrna", "nascent_cbca_restrictor", "extended_cbca_ncrna",
))
parts: tuple[Component, ...] = (
    Access(pool=z.bridge).named("zc3h4_access"),
    Access(pool=early).named("cbca_nascent_access"),
    Access(pool=delayed).named("cbca_delayed_access"),
    NascentRestriction(early=early, delayed=delayed, extended=extended, short=z.cargo,
                       held=z.restricted, factor=z.bridge, partner=z.wdr82),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
