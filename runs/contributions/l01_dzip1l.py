"""Transition-zone organization and net PKD2 arrival.

Q8IYY4, PMID 28530676 reports SEPT2 association and impaired ciliary
polycystin localization in DZIP1L deficiency. Test whether organization
of the transition zone improves retention during entry. Resolve net
arrival only, without assigning direct PKD2 binding or altered Rab8A
exchange. Compare PKD2 sodium influx as DZIP1L varies at matched
SEPT2 and Rab8A. Count paired once for each organizer and sum waiting
and arrived chains plus four chains per assembled channel.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, reads_amount, reads_flow, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l08_rabin8 import delivery
from runs.nuclear_inventory import cell


class TransitionZone(Component):
    source = (
        "One accessible septin site per DZIP1L, borrowing EVC 1 T "
        "unit pairing and 4 T residence. Treat existing arrival as "
        "the basal route. Assume an additional retained fraction "
        "equal to half that route at 1 U occupied sites, saturating "
        "at one additional basal flux."
    )
    organizer: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    localize = cycle(rate=bind * organizer * site,
                     per_cycle=[move(1, site, paired), spend(1, organizer)])
    leave = cycle(rate=off * paired,
                  per_cycle=[move(1, paired, site), form(1, organizer)])
    # The retention factor (1 + paired / (half + paired)) on ciliary channel delivery is applied in
    # l11_rab19.MembraneGrowth.capacity. A rate takes one replacement, and that one carries both.


organizer, site, paired = (cell.stock(cilium, name, U) for name in
                           ("dzip1l", "transition_zone_sept2_sites", "dzip1l_sept2"))
parts: tuple[Component, ...] = (
    TransitionZone(organizer=organizer, site=site, paired=paired),
)
start: dict[Stock, Quantity] = {organizer: 0 * U, site: 0 * U, paired: 0 * U}
