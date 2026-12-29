"""One ER-assembled ATP8B2-CDC50B cohort competes for COPII capacity.

CPX-6303 Description (ECO:0000353) motivates CDC50-dependent delivery.
HeLa surface biotinylation and fluorescent phospholipid uptake experiments
(PMC4246107) support PC flipping by surface ATP8B2. Borrow substrate and
direction only. The assay does not establish CDC50B-specific kinetics.
Model PC leaflet imbalance as an output, without assuming a budding law.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow
from runs.contributions import l11_copii as coat
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c


class SurfaceFlip(Component):
    source = (
        "CPX-6303. Use the shared cargo delivery delay and assume one ATP "
        "per inward PC transfer. At 1 U ATP and pump, assume turnover of "
        "one leaflet pool per T, faster than surface arrival."
    )
    golgi: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    arrival = parameter(0.5 / T, nonnegative=True)
    efficiency = parameter(1 / (U * U * T), nonnegative=True)
    deliver = flow(source=golgi, target=active, rate=arrival * golgi)
    flip = cycle(
        rate=efficiency * active * outer * atp,
        per_cycle=[spend(1, atp), spend(1, outer), form(1, inner), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


er = cell.stock(cytosol, "er_atp8b2_cdc50b", U)
loaded = cell.stock(cytosol, "copii_atp8b2_cdc50b", U)
outbound = cell.stock(cytosol, "outbound_atp8b2_cdc50b", U)
golgi = cell.stock(cytosol, "golgi_atp8b2_cdc50b", U)
active = cell.stock(cytosol, "surface_atp8b2_cdc50b", U)
outer = cell.stock(cytosol, "outer_pc", U)
inner = cell.stock(cytosol, "inner_pc", U)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                      arrived=golgi).named("export_atp8b2")
transport = SurfaceFlip(golgi=golgi, active=active, outer=outer, inner=inner,
                        atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(er, 0.05 * U / T, source="Assume slow provision of assembled ER complexes.")
loss = degradation(active, 0.1 / T, source="Assume 10 T surface lifetime after arrival.")
parts: tuple[Component, ...] = (
    export, transport, supply, loss,
    # Several pumps and transfer proteins spend the outer PC leaflet:
    # ATP8B2 with either CDC50B or CDC50A (l11b_atp8b2_cdc50a), ATP10A,
    # ATP10D, ABCA1, ABCB4, the scramblases and secreted PLA2. It carried
    # no allocation policy, so those simultaneous draws were unbounded.
    Access(pool=outer).named("outer_pc_access"),
    # The inner leaflet is spent by every outward instance: ABCA1 in
    # l09_abca1, its PLTP-occupied form in l08_pltp_abca1 and its
    # PKA-marked form in l08b_abca1_pka. It had no policy either.
    Access(pool=inner).named("inner_pc_access"),
)
# Track a synthetic external PC pulse and only newly supplied pumps.
start: dict[Stock, Quantity] = {
    er: 0 * U, loaded: 0 * U, outbound: 0 * U, golgi: 0 * U, active: 0 * U,
    outer: 1 * U, inner: 0 * U,
}
