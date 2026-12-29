"""O75665. PMID 24089205 distinguishes autophagy-sensitive satellite
OFD1 from retained centriolar protein. Model a satellite-directed pulse
separate from l12_c2cd3.ofd1. Assume common PCM1 capacity with C2CD3,
without requiring identical molecular contacts. This is a competition
hypothesis, not a prediction of the sign of net ciliary growth.

At matched OFD1 compare C2CD3 residence with and without available
LC3 conjugates. Count free satellite slots plus C2CD3-bound plus
OFD1-bound. PCM1 stays behind on cargo capture. Count one OFD1 from
the pulse through lysosomal arrival, excluding subsequent proteolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l09_phagophore as ph, l09_reformation as lys
from runs.contributions.l12_c2cd3_capture import slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteSelection(Component):
    source = __doc__
    incoming: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    e2: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    # Use C2CD3 reference residence and the same 1/T unit-input
    # LC3 lipidation and enclosure as l09_phagophore.Lipidation.
    limit = parameter(2 / T, nonnegative=True)
    shared = share(available, capacity=limit * available, grant=proportional)
    exits = share(held, capacity=limit * held, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    coupling = parameter(1 / (U * U * U * T), nonnegative=True)
    occupy = cycle(rate=bind * incoming * available,
                   per_cycle=[move(1, incoming, held), spend(1, available)])
    detach = cycle(rate=off * held, per_cycle=[move(1, held, incoming), form(1, available)])
    select = cycle(rate=coupling * enzyme * held * charged * lipid,
                   per_cycle=[move(1, held, closed), form(1, available), move(1, charged, e2), spend(1, lipid)],
                   publish_extent=True)


incoming, held, closed, delivered = (
    cell.stock(cytosol, label + "_ofd1", U)
    for label in ("satellite_directed", "pcm1_bound", "autophagic", "lysosomal")
)
parts: tuple[Component, ...] = (
    SatelliteSelection(incoming=incoming, available=slots, held=held, enzyme=ph.active,
                       charged=ph.charged, lipid=ph.lipid, e2=ph.atg3, closed=closed),
    ph.AutophagicDelivery(closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered,
                          outer=ph.outer, available=lys.ready, spent=lys.spent).named("satellite_ofd1_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (incoming, held, closed, delivered)}
