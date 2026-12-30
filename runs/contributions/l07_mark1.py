"""A neuronal MAPT 4R pulse can limit kinesin track availability.

Q9P0L2 RHEA:17989. PMID 10542369 supports MARK-family phosphorylation
and microtubule release. Select MARK1 and count one effective serine
modification per released tau. PMID 29662074 shows lattice competition
between tau and MAP7. Transfer that direction to the MAP7D2 paralog
as a hypothesis. Model a separate pulse of undecorated lattice with
available MAP7D2. Capture commits MAP7D2 over this window to existing
reusable kinesin sites. Do not remove prior decorated sites.

Resolve export and translation of only l08_srsf11's included 4R branch.
Compare equal MAPT input and vacant lattice at differing MARK1 supply.
Count vacant, tau-bound, decorated and motor-occupied tracks together.
Each modified tau carries one ATP-derived phosphate, with no rebinding
or phosphatase over the short interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l08_srsf11 import four
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_map7d2 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TrackChoice(Component):
    source = (
        "Assume export in 1 T. Match l12_map7d2 unit encounter and 2 T "
        "tau residence. Assume 1 T phosphorylation at unit kinase and ATP."
    )
    precursor: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    tau: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    map7: Stock = reads_amount(U)
    decorated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    export = flow(source=precursor, target=message, rate=transit * precursor)
    occupy = cycle(rate=bind * tau * bare, per_cycle=[spend(1, tau), move(1, bare, bound)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, bare), form(1, tau)])
    phosphorylate = cycle(rate=activity * kinase * bound * atp,
                          per_cycle=[move(1, bound, bare), form(1, marked), move(1, atp, adp)],
                          publish_extent=True)
    decorate = cycle(rate=bind * map7 * bare, per_cycle=[move(1, bare, decorated), spend(1, map7)])


message, inactive, engaged, tau, bound, marked, bare, map7, kinase = (
    cell.stock(cytosol, name, U) for name in (
        "mapt_4r_message", "mapt_4r_inactive", "mapt_4r_ribosomes", "free_tau_4r",
        "lattice_tau_4r", "phospho_tau_4r", "available_axonal_tracks", "free_map7d2", "active_mark1",
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, engaged, tau, bound, marked, bare, map7, kinase)}
# Newly supplied MARK1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_mark1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as mark1_location
from runs.nuclear_inventory import cell as mark1_inventory
from runs.contributions.l09_turnover import Access as mark1_access
mark1_unloaded = mark1_inventory.stock(mark1_location, "mark1_unloaded", U)
mark1_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("mapt_4r_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=tau).named("translate_mapt_4r"),
    synthesis(mark1_unloaded, 0 * U / T, source="Optional neuronal kinase supply."),
    degradation(mark1_unloaded, mark1_retirement, source="Assume 10 T active lifetime."),
    RemodelerAccess(pool=bare).named("axonal_track_access"),
    RemodelerAccess(pool=bound).named("tau_lattice_access"),
    TrackChoice(precursor=four, message=message, bare=bare, tau=tau, bound=bound, kinase=kinase,
                marked=marked, map7=map7, decorated=sites, atp=atp_c, adp=adp_c),
)
start[mark1_unloaded] = 0 * U
parts = (*parts,
    mark1_access(pool=mark1_unloaded).named("bl_mark1_unloaded_access"),
    mark1_access(pool=kinase).named("bl_mark1_competent_access"),
)
