"""At matched IP3 input compare calcium release and cortical insulin
departure after GLP1R activation. Count four ITPR2 subunits and one
effective PKA phosphate in each sensitized state. No reset of this
mark during the short pulse. Each calcium leaves the same finite ER.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l03_pkig import active, atp_c, adp_c
from runs.contributions.l08_itpr2 import channel, closed, ip3, stored, calcium
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SensitizedGate(Component):
    source = (
        "R-HSA-381644 PMID 19608738 recombinant IP3R2 Ser937-dependent "
        "increase in open probability. Select PKA alpha and one effective "
        "mark per closed tetramer. Borrow PLN 0.25/(U² T) transfer. "
        "Test half the reference ligand midpoint to favor opening at "
        "submaximal IP3. No direct opening without IP3. Preserve closure, "
        "unit conductance and negligible ligand depletion. Magnitude and "
        "transfer to human beta cells assumed."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    store: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    shift = parameter(0.5, within=(0.01, 10))
    _site = ligand / (ligand + shift * channel.midpoint)
    _pair = _site * _site
    mark = cycle(rate=transfer * kinase * substrate * atp,
                 per_cycle=[move(1, substrate, marked), move(1, atp, adp)], publish_extent=True)
    gate = flow(source=marked, target=opened, rate=channel.activation * marked * _pair * _pair)
    shut = flow(source=opened, target=marked, rate=channel.closing * opened)
    release = flow(source=store, target=cyt, rate=channel.conductance * opened * store,
                   publish_total=True)


marked = cell.stock(cytosol, "pka_marked_itpr2_closed", U)
opened = cell.stock(cytosol, "pka_marked_itpr2_open", U)
parts: tuple[Component, ...] = (
    Access(pool=closed).named("itpr2_closed_access"),
    SensitizedGate(kinase=active, substrate=closed, marked=marked, opened=opened,
                   ligand=ip3, store=stored, cyt=calcium, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U, opened: 0 * U}
