"""Resolve the other SRSF11/RBM4 product. Vary exon choice at equal
precursor and compare ribosome occupancy and MAP7D2 access. Count
one track per bound 3R or 4R and include both translated populations
separately. No additional tubulin synthesis. Use a brief low kinase pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l07_mark1 import bare
from runs.contributions.l08_srsf11 import three
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThreeRepeatAssociation(Component):
    source = (
        "P10636, PMID 1918161 and PMID 8120098, purified tau binding "
        "and a 4R-specific interaction. Assume 3R occupies the same "
        "effective patches with half the 4R residence (1 T). Borrow "
        "l07_mark1 export, translation and capture scales. No resolved "
        "3R phosphorylation in this cohort."
    )
    nuclear: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    export = flow(source=nuclear, target=message, rate=transit * nuclear)
    bind = cycle(rate=capture * free * track,
                 per_cycle=[move(1, track, bound), spend(1, free)], publish_extent=True)
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, track), form(1, free)])


message, inactive, engaged, tau, bound = (
    cell.stock(cytosol, name, U) for name in (
        "mapt_3r_message", "mapt_3r_inactive", "mapt_3r_ribosomes", "free_tau_3r", "lattice_tau_3r",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("mapt_3r_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=tau).named("translate_mapt_3r"),
    ThreeRepeatAssociation(nuclear=three, message=message, free=tau, track=bare, bound=bound),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, engaged, tau, bound)}
