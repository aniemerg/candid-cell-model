"""A finite surface pulse, separate from the generic MYO6 protein cohort.

R03 CPX-130 (ECO:0000353), Description and Complex assembly. Assume one
P07355 per Q8NBP7 from heterodimer annotation, (0) counts unresolved.
PMID 22848640 reports competition with LDLR in a soluble ectodomain assay.
Use reversible sequestration without converting peptide IC50 to affinity.
PMC2526098 motivates lysosomal routing, not direct LDLR proteolysis. Assume
a PCSK9-responsive context, unlike resistant fibroblasts (PMID 24296664).
Surface labels include the adjacent extracellular face, as location tags
on the cytosolic membrane inventory. No cytosolic entry of soluble PCSK9.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l08_commander import commander, localized
from runs.contributions.l11_dab2 import pit
from runs.contributions.l11_recycling import EndocyticRecycling
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorSorting(Component):
    source = (
        "PMC1635374, Dab2 and ARH redundancy in LDLR uptake. Assume equal "
        "basal and Dab2 routes at 1 U pit adaptor. doi:10.1038/ncomms10961 "
        "links CCC and WASH to LDLR recycling. Reuse Commander sorting rate "
        "and the RAB11B return approximation for this separate cohort. "
        "Restrict diversion to joint entry with one mature PCSK9. Irreversible "
        "commitment represents loss from recycling, not completed digestion."
    )
    annexin: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    shielded: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    recycling: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    sorter: Stock = reads_amount(U)
    # Assume binding and uptake on the same 1 T scale at unit inputs,
    # residence 2 T, and combined receptor uptake limited to one pass per T.
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(1 / T, nonnegative=True)
    pit_scale = parameter(1 / U, nonnegative=True)
    routing = parameter(1 / U, nonnegative=True)
    association = cycle(
        rate=binding * annexin * ligand,
        per_cycle=[spend(1, annexin), spend(1, ligand), form(1, shielded)],
    )
    dissociation = cycle(
        rate=release * shielded,
        per_cycle=[spend(1, shielded), form(1, annexin), form(1, ligand)],
    )
    _entry = uptake * surface * (1 + pit_scale * adaptor) / 2
    internalize = flow(source=surface, target=recycling, rate=_entry, publish_total=True)
    divert = cycle(
        rate=_entry * routing * ligand,
        per_cycle=[spend(1, surface), spend(1, ligand), form(1, committed)],
        publish_extent=True,
    )
    access = share(surface, capacity=uptake * surface, grant=proportional)
    availability = share(ligand, capacity=2 * uptake * ligand, grant=proportional)
    limit = share(recycling, capacity=commander.sorting * sorter * recycling, grant=proportional)


annexin = cell.stock(cytosol, "surface_anxa2", U)
ligand = cell.stock(cytosol, "surface_pcsk9", U)
shielded = cell.stock(cytosol, "surface_anxa2_pcsk9", U)
surface = cell.stock(cytosol, "surface_ldlr", U)
internal = cell.stock(cytosol, "recycling_ldlr", U)
committed = cell.stock(cytosol, "lysosome_bound_pcsk9_ldlr", U)
sorting = ReceptorSorting(
    annexin=annexin, ligand=ligand, shielded=shielded, adaptor=pit,
    surface=surface, recycling=internal, committed=committed, sorter=localized,
)
recycle = EndocyticRecycling(inside=internal, exposed=surface).named("ldlr_return")
parts: tuple[Component, ...] = (sorting, recycle)
# Equal synthetic surface pulses. No ongoing synthesis or replacement.
start: dict[Stock, Quantity] = {
    annexin: 1 * U, ligand: 1 * U, surface: 1 * U,
    shielded: 0 * U, internal: 0 * U, committed: 0 * U,
}
