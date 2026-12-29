"""Conditional HARE clearance of HA and chondroitin sulfate D.

Supply STAB2 in a clearance context where released HAS1 material is
accessible and l12_ust marks 6-sulfated chains, creating CS-D sites.
Count HA in disaccharide tracer equivalents throughout, CS-D in chain
equivalents. Include each occupied state once in total receptor capacity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_has1 import repeats
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l12_ust import marked_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HareUptake(Component):
    source = (
        "R-HSA-2203479, PMID 18499864 recombinant human HARE and cell "
        "uptake assays show overlapping HA and CS-D binding. Normalize "
        "one accessible labeled repeat per HA chain with remaining "
        "polymer implicit. No isolated disaccharide binding inferred. "
        "Assume equal uptake kinetics as a null comparison and borrow "
        "MSR1 capture and 2 T release and recycling times. Track arrival "
        "before lysosomal digestion."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=encounter * receptor * ligand,
                 per_cycle=[move(1, ligand, occupied), spend(1, receptor)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, ligand), form(1, receptor)])
    deliver = cycle(rate=uptake * occupied,
                    per_cycle=[move(1, occupied, internal), form(1, receptor)], publish_extent=True)


class HareAccess(Component):
    source = "Allow both reference ligand encounters per T."
    sites: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(sites, capacity=limit * sites, grant=proportional)


free = cell.stock(cytosol, "surface_stab2", U)
ha = cell.stock(cytosol, "stab2_ha", U)
cs = cell.stock(cytosol, "stab2_cs_d", U)
ha_in = cell.stock(lysosome, "ha_repeat_tracer", U)
cs_in = cell.stock(lysosome, "cs_d_chain_tracer", U)
parts: tuple[Component, ...] = (
    HareAccess(sites=free),
    HareUptake(receptor=free, ligand=repeats, occupied=ha, internal=ha_in).named("hare_ha"),
    HareUptake(receptor=free, ligand=marked_out, occupied=cs, internal=cs_in).named("hare_cs_d"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, ha, cs, ha_in, cs_in)}
