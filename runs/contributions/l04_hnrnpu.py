"""A promoter-associated Pol II subpool can still enter the pause.

Q00839 GO:0000993 and GO:0001097. Human holoenzyme and promoter
association data (PMID 10490622) support HNRNPU recruitment with Pol II
and departure before productive elongation. Count binding-competent
units in a closed pulse. Treat their occupancy as a delay within the
existing lumped initiation interval. Do not permanently exclude bound
polymerase from initiation. Allow release to free enzyme or slower
progression directly into the same paused state. Both routes to pausing
read the same Mediator docking and chromatin gate.

Assume half the unbound entry rate while occupied. Association and
departure use the 1 T loading scale. No absolute timing or bulk bound
fraction is known. The extended polymerase balance includes bound here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import accessibility as ac
from runs.contributions import l04_mediator_pic as pic
from runs.nuclear_inventory import cell, nucleus


class HoloenzymeContact(Component):
    source = "Q00839. Track one factor per bound Pol II equivalent, with rapid scaffold reuse."
    free: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    mediator: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    relative = parameter(0.5, within=(0, 1))
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    exits = share(bound, capacity=ceiling * bound, grant=proportional)
    bind = cycle(
        rate=association * factor * free,
        per_cycle=[spend(1, factor), spend(1, free), form(1, bound)],
    )
    release = cycle(
        rate=dissociation * bound,
        per_cycle=[spend(1, bound), form(1, factor), form(1, free)],
    )
    initiate = cycle(
        rate=relative * ac.pausing.loading * ac.pausing.per_core * mediator
        * ac.recruitable.of(bound, opened, closed),
        per_cycle=[spend(1, bound), form(1, factor), form(1, paused)],
        publish_extent=True,
    )


free = cell.stock(nucleus, "competent_hnrnpu", U)
bound = cell.stock(nucleus, "hnrnpu_pol_ii", U)
contact = HoloenzymeContact(
    free=ac.free, factor=free, bound=bound, paused=ac.paused,
    mediator=pic.docked, opened=ac.opened, closed=ac.closed,
)
parts: tuple[Component, ...] = (contact,)
# Supply this subfraction explicitly in comparisons.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
