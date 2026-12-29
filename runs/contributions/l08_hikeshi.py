"""Reactome R-HSA-5252041. Heat-responsive transport in mammalian
cells (PMID 22541429) couples Hikeshi binding to the nucleotide state
of Hsp70. Track HSPA8, drawn from the same recruitable cytosolic
pool used for auxilin-mediated uncoating and LAMP2A presentation.

Pulse transport-competent carrier only in the relevant cell state.
Count one HSPA8 in each loaded form and in nuclear HSPA8:ADP. Count
one adenylate there too. Phosphate joins the diffusible pool. No
assumption of immediate chaperone return or nuclear client repair.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l08_nup98 import resident, primed
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class HikeshiImport(Component):
    source = (
        "Assume rapid ATP loading before capture and J-protein assistance "
        "at nuclear release. Borrow mRNA carrier scales of 1/T per unit "
        "pore cohort and 0.75/T for return. NUP98 occupancy proxies intact "
        "pores, without implying exclusive binding to NUP98."
    )
    carrier: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    passage = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    recycling = parameter(0.75 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * carrier * cargo * atp,
                 per_cycle=[move(1, carrier, loaded), spend(1, cargo), spend(1, atp)])
    enter = flow(source=loaded, target=arrived, rate=passage * loaded * (pore + primed),
                 publish_total=True)
    unload = cycle(rate=hydrolysis * arrived,
                   per_cycle=[move(1, arrived, empty), form(1, retained), form(1, pi)],
                   publish_extent=True)
    recycle = flow(source=empty, target=carrier, rate=recycling * empty * (pore + primed),
                   publish_total=True)


carrier = cell.stock(cytosol, "transport_competent_hikeshi", U)
loaded = cell.stock(cytosol, "hikeshi_hspa8_atp", U)
arrived = cell.stock(nucleus, "imported_hikeshi_hspa8_atp", U)
retained = cell.stock(nucleus, "nuclear_hspa8_adp", U)
empty = cell.stock(nucleus, "unloaded_hikeshi", U)
route = HikeshiImport(carrier=carrier, cargo=hspa8, atp=atp_c, loaded=loaded, pore=resident,
                      primed=primed, arrived=arrived, retained=retained, pi=phosphate_c, empty=empty)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="No further supply during the optional carrier pulse."),
    degradation(carrier, 0.05 / T, source="Borrow free HSPA8 lifetime of 20 T."),
    SharedDraw(pool=carrier).named("cytosol_transport_competent_hikeshi_shared_draw"),
)
start: dict[Stock, Quantity] = {
    carrier: 0 * U, loaded: 0 * U, arrived: 0 * U, retained: 0 * U, empty: 0 * U,
}
