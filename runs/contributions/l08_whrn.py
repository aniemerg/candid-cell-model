"""Whirlin retention in an optional sensory surface cohort.

Q9P202 WHRN, GO:0005515. PII S0167488915003699 reports association
in rat nociceptors and increased clustering and stability in heterologous
cells. Borrow the retention direction. Surface capture of closed channels
only and reduced removal while bound are replaceable hypotheses.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_trpv1 as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WhirlinSites(Component):
    source = (
        "One site per tetramer. Keep stimulus, gating and permeabilities "
        "identical to mobile TRPV1. Holding the channel does not silence "
        "it. Assume a 4 T residence and compare with mobile internalization "
        "on the same scale. Count internalized channels without degradation."
    )
    mobile: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    ca_o: Stock = reads_amount(U)
    ca_i: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    removal = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(mobile, capacity=ceiling * mobile, grant=proportional)
    bind = cycle(rate=capture * mobile * available,
                 per_cycle=[spend(1, mobile), spend(1, available), form(1, held)])
    detach = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, available), form(1, mobile)])
    remove = flow(source=mobile, target=internal, rate=removal * mobile)
    gate = flow(source=held, target=conducting, rate=tr.pulse.stimulus * tr.pulse.opening * held)
    close = flow(source=conducting, target=held, rate=tr.pulse.closing * conducting)
    calcium = flow(source=ca_o, target=ca_i, rate=tr.pulse.ca_flux * conducting * ca_o,
                   publish_total=True)
    sodium = flow(source=na_o, target=na_i, rate=tr.pulse.na_flux * conducting * na_o,
                  publish_total=True)


free, held, opened, internal = (
    cell.stock(cytosol, name, U) for name in (
        "free_whrn_sites", "whrn_closed_trpv1", "whrn_open_trpv1", "internal_trpv1",
    )
)
sites = WhirlinSites(mobile=tr.closed, available=free, held=held, conducting=opened,
                     internal=internal, ca_o=tr.bath, ca_i=tr.calcium,
                     na_o=tr.sodium_out, na_i=tr.sodium_in)
parts: tuple[Component, ...] = (sites,)
# Supply 0.5 U sites per 1 U closed tetramer. Held + opened is retained.
# Include internal and both retained states in the tetramer balance.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, held, opened, internal)}
