"""Q6IPU0. CENP-P/O assembly before exposure of PLK1 docking scaffolds.

PMC3445539, human cell imaging and loading measurements, support
CENP-P/O heterodimers and stepwise kinetochore assembly during S phase.
Capture the pair on an available CCAN contact and require one each
of Q, U and R for mature occupancy. Treat their arrival as concerted
for bookkeeping. No soluble pentamer assumed. Restrict this route to
newly exposed scaffolds, separate from mitotic subunit capture.

Reassign assembled input to nuclear components during the intervening
interval before mitosis. Compare limiting P at matched O and CCAN
with CDK1 and PLK1 available after envelope breakdown. Count one
P and O per pair through presentation and two potential PLK1 slots
per fully marked module. No fresh sites from envelope breakdown alone.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l07_cenpq import assembled
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_mis18 import renewal
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class PoContact(BAF45Binding):
    source = "Match CENP-H/K encounters at 1/(U T) with assumed 2 T residence."


class PoMaturation(Component):
    source = "Assume stable commitment in 1 T at unit partners. Borrow CENP-M exposure timing."
    bound: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    u: Stock = reads_amount(U)
    r: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    k = parameter(1 / (U * U * U * T), nonnegative=True)
    complete = cycle(rate=k * bound * q * u * r * (1 - renewal.mitotic),
                     per_cycle=[move(1, bound, mature), spend(1, q), spend(1, u), spend(1, r)])
    present = flow(source=mature, target=exposed,
                   rate=renewal.exposure * renewal.mitotic * mature, publish_total=True)


p, o, pair, site, bound, q, u, r, mature = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_cenpp", "free_cenpo", "cenp_po", "ccan_po_site", "ccan_po", "free_cenpq",
    "free_cenpu", "free_cenpr", "ccan_opqur",
))
parts: tuple[Component, ...] = (
    PoContact(scaffold=p, partner=o, assembled=pair).named("cenp_po_pair"),
    PoContact(scaffold=site, partner=pair, assembled=bound).named("cenp_po_anchor"),
    PoMaturation(bound=bound, q=q, u=u, r=r, mature=mature, exposed=assembled),
    RemodelerAccess(pool=pair).named("cenp_po_pair_access"),
    RemodelerAccess(pool=bound).named("cenp_po_anchor_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
