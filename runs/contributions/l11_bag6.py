"""Conditional TA-client pulse feeding existing SNAP23-STX4 assembly.

Seed SGTA-bound VAMP2 with SNAP23. Compare assembled SNARE sets and
shared COPII capacity without BAG6. Client, bridge, loaded, inserted,
coated and outbound each count one VAMP2 before the available pool.
Bridge retains one SGTA, one BAG6 complex and one ATP-loaded TRC40.
Loaded retains TRC40 and ATP. Processed and docked instead retain ADP,
TRC40 and one VAMP2. Docked also holds one WRB-CAML site. Compare
receptor availability and export while varying receptor assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_snap23 import vamp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TailHandoff(Component):
    source = (
        "R-HSA-9617596. Shao et al., Science 2017, reconstituted rapid "
        "SGTA transfer through BAG6-GET4-UBL4A to TRC40. PMID 21444755 "
        "supports WRB as ER receptor. Select a targeting-competent VAMP2 "
        "pulse. R-HSA-9609899 and PMC3651441 support one hydrolysis "
        "round before receptor docking. Borrow Get3 order for TRC40 "
        "and one effective ATP per dimer. Assume 1 T processing and "
        "1 T docking at unit WRB-CAML, two unit hazards of access, "
        "no alternate quality-control fate for this client, "
        "and rapid post-Golgi redistribution. Assume handoff takes 0.5 T "
        "versus 1 T unit capture and insertion. Cap access at twice "
        "capture demand. Stable scaffolds, protected engaged TRC40."
    )
    client: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    atpase: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    sgta: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * U * T), nonnegative=True)
    transfer = parameter(2 / T, nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(atpase, capacity=limit * atpase, grant=proportional)
    sites = share(receptor, capacity=limit * receptor, grant=proportional)
    assemble = cycle(rate=binding * client * scaffold * atpase * atp,
                     per_cycle=[move(1, client, bridge), spend(1, scaffold),
                                spend(1, atpase), spend(1, atp)])
    handoff = cycle(rate=transfer * bridge,
                    per_cycle=[move(1, bridge, loaded), form(1, sgta), form(1, scaffold)])
    hydrolyze = cycle(rate=hydrolysis * loaded,
                      per_cycle=[move(1, loaded, processed), form(1, pi)])
    dock = cycle(rate=docking * receptor * processed,
                 per_cycle=[move(1, processed, docked), spend(1, receptor)])
    insert = cycle(rate=insertion * docked,
                   per_cycle=[move(1, docked, inserted), form(1, atpase), form(1, adp),
                              form(1, receptor)], publish_extent=True)


scaffold = cell.stock(cytosol, "bag6_get4_ubl4a", U)
atpase = cell.stock(cytosol, "available_asna1_dimers", U)
sgta = cell.stock(cytosol, "available_sgta", U)
receptor = cell.stock(cytosol, "er_wrb_caml", U)
processed = cell.stock(cytosol, "vamp2_asna1_adp", U)
docked = cell.stock(cytosol, "er_wrb_caml_vamp2_asna1_adp", U)
client, bridge, loaded, inserted, coated, outbound = (
    cell.stock(cytosol, "vamp2_" + state, U)
    for state in ("sgta", "bag6_targeting", "asna1_atp", "er", "copii", "outbound")
)
route = TailHandoff(client=client, scaffold=scaffold, atpase=atpase, bridge=bridge, sgta=sgta,
                    processed=processed, docked=docked,
                    loaded=loaded, receptor=receptor, inserted=inserted, atp=atp_c, adp=adp_c, pi=phosphate_c)
export = coat.Budding(cargo=inserted, capacity=coat.free, loaded=coated,
                      outbound=outbound, arrived=vamp).named("vamp2_export")
parts: tuple[Component, ...] = (
    route, export,
    *(synthesis(s, 0.1 * U / T, source="Assume unit free complex at steady supply.") for s in (atpase, receptor)),
    *(degradation(s, 0.1 / T, source="Borrow 10 T lifetime from EMC.") for s in (atpase, receptor)),
)
start: dict[Stock, Quantity] = {
    processed: 0 * U, docked: 0 * U,
    scaffold: 1 * U, atpase: 1 * U, receptor: 1 * U, sgta: 0 * U,
    client: 0 * U, bridge: 0 * U, loaded: 0 * U, inserted: 0 * U, coated: 0 * U, outbound: 0 * U,
}
