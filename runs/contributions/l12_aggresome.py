"""Optional pulse of HDAC6-bound polyubiquitinated aggregate cargo.

Reactome R-HSA-9646685 and PMID 10491388 support dynein-dependent
movement to the organizing center. Pool vimentin enclosure at arrival,
assuming sufficient local filament. PMID 17580304 supports LC3 binding
by p62 and clearance of ubiquitinated inclusions. Restrict to accessible
p62-eligible patches and count delivery, without assuming digestion.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions import l09_phagophore as ph, l09_reformation as lys
from runs.contributions.l03_sqstm1 import receptor
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import dynein, dynactin, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AggregateReturn(Component):
    source = (
        "Assume one motor complex and dynactin per mobile patch. Use "
        "Reactome R-HSA-9646390 and PMID 12024216 support HDAC6 "
        "association with microtubules. Hold one lattice dimer equivalent "
        "per patch through unloading. Borrow l11_dynactin ATP trip cost and 1 T transit at unit ATP. Assume 1 T unload "
        "delay and the p62 encounter scale of mitochondrial patches."
    )
    cargo: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(adapter, capacity=ceiling * adapter, grant=proportional)
    # Synthetic 1 T boarding at unit available lattice. Bound positions
    # cannot shrink or recruit COPI during this trip.
    lattice_access = share(track, capacity=ceiling * track, grant=proportional)
    boarding = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    target = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * motor * scaffold * cargo,
                 per_cycle=[move(1, cargo, waiting), spend(1, motor), spend(1, scaffold)])
    board = cycle(rate=boarding * waiting * track,
                  per_cycle=[move(1, waiting, moving), spend(1, track)], publish_extent=True)
    deliver = cycle(rate=travel * moving * atp,
                    per_cycle=[move(1, moving, docked), move(1, atp, adp), form(1, pi)])
    unload = cycle(rate=release * docked, publish_extent=True,
                   per_cycle=[move(1, docked, released), form(1, motor), form(1, scaffold), form(1, track)])
    recruit = cycle(rate=target * released * adapter,
                    per_cycle=[move(1, released, cluster), spend(1, adapter)])


cargo, waiting, moving, docked, released, cluster, closed, delivered = (
    cell.stock(cytosol, stage + "_hdac6_ub_aggregate", U)
    for stage in ("free", "dynein", "on_track_dynein", "mtoc_dynein", "vimentin", "sqstm1", "closed", "lysosomal")
)
route = AggregateReturn(cargo=cargo, motor=dynein, scaffold=dynactin, track=polymer,
                        waiting=waiting, moving=moving, docked=docked, released=released, adapter=receptor,
                        cluster=cluster, atp=atp_c, adp=adp_c, pi=phosphate_c)
closure = ph.Expansion(catalyst=ph.active, cargo=cluster, charged=ph.charged, lipid=ph.lipid,
                       closed=closed).named("aggregate_expansion")
fusion = ph.AutophagicDelivery(closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered,
                               outer=ph.outer, available=lys.ready, spent=lys.spent).named("aggregate_fusion")
parts: tuple[Component, ...] = (route, closure, fusion)
# Waiting, moving and docked retain one motor set each. Compare BICD2 transport at
# different release rates. All eight stages retain one aggregate equivalent.
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, waiting, moving, docked, released, cluster, closed, delivered)}
