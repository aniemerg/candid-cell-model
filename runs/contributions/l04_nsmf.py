"""Q6X4W1, PMID 23452857. Synaptic NMDA receptor activity
supports ERK-dependent Jacob S180 phosphorylation and movement
of a protected Jacob/ERK complex. Resolve a supplied synaptic
cohort only. Use conducting GluN1/2A as a proxy for kinase access,
without attributing this route exclusively to that subtype.
Assume permissive internexin and motor machinery. One active
ERK2 travels per Jacob and rejoins the nuclear DUSP1 substrate
pool upon arrival. Keep Jacob marked for this interval.

At matched active ERK2 compare nuclear delivery and cytosolic
ERK2 available for other substrates as channel occupancy varies.
Include transit in the ERK2 and Jacob balances, with three
phosphates in transit, two on ERK2 and one on Jacob.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_grin1 import opened
from runs.contributions.l12_dusp1 import active, marked, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class JacobTransit(Component):
    source = "Assume 1 T unit encounter at saturation, half access at 1 U open and 2 T transit as for ERK exchange."
    channel: Stock = reads_amount(U)
    erk: Stock = reads_amount(U)
    jacob: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    transport = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=transfer * erk * jacob * atp * channel / (1 * U + channel),
                 per_cycle=[move(1, jacob, moving), spend(1, erk), move(1, atp, adp)])
    import_pair = cycle(rate=transport * moving,
                        per_cycle=[move(1, moving, arrived), form(1, nuclear)], publish_extent=True)


jacob = cell.stock(cytosol, "synaptic_nsmf", U)
moving = cell.stock(cytosol, "nsmf_ps180_erk2_transit", U)
arrived = cell.stock(nucleus, "nsmf_ps180", U)
parts: tuple[Component, ...] = (
    JacobTransit(channel=opened, erk=active, jacob=jacob, moving=moving,
                 nuclear=marked, arrived=arrived, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {jacob: 0 * U, moving: 0 * U, arrived: 0 * U}
