"""R-HSA-8855711. Recycle ligand-competent hepatic ASGPR.

PMIDs 12089159, 2834401, 12171918 and 12359251. Select already
palmitoylated ASGR1/ASGR2 complexes with multivalent terminal
Gal/GalNAc cargo exposed by desialylation. One effective receptor
unit per glycoprotein without fixing H1:H2 stoichiometry. Human
cell data distinguish binding from subsequent productive uptake.
Model only the productive cohort with calcium available outside
and acid-dependent dissociation implicit in endosomal delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_vtn_uptake import VitronectinUptake
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l08_zinc import lysosome
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HepaticGlycoproteinUptake(VitronectinUptake):
    source = (
        "Borrow the vitronectin itinerary of 1 T unit surface "
        "capture and coat recruitment, 2 T dissociation time and "
        "1 T uncoating with cargo separation. Return one shared "
        "clathrin slot on separation. No soluble cytosolic cargo."
    )


class GlycoproteinSorting(Component):
    source = (
        "Assume 2 T return of the sorting-endosome receptor and "
        "2 T ligand transit to lysosome by analogy to GM2 entry. "
        "Route-specific depalmitoylation and reactivation implicit. "
        "Stop before proteolysis. Receptor conserved over this pulse."
    )
    internal: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    recycle = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(0.5 / T, nonnegative=True)
    restore = flow(source=internal, target=surface, rate=recycle * internal, publish_total=True)
    sort = flow(source=cargo, target=arrived, rate=delivery * cargo, publish_total=True)


surface, site, bound, pit, internal, cargo = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "surface_palm_asgr1_asgr2", "external_asialoglycoprotein", "surface_asgr_ligand",
        "coated_asgr_ligand", "endosomal_asgr", "endosomal_asialoglycoprotein",
    )
)
arrived = cell.stock(lysosome, "asialoglycoprotein", U)
route = HepaticGlycoproteinUptake(receptor=surface, site=site, bound=bound, coat=lattice,
                                 pit=pit, internal=internal, cargo=cargo)
sorting = GlycoproteinSorting(internal=internal, surface=surface, cargo=cargo, arrived=arrived)
parts: tuple[Component, ...] = (route, sorting)
# At fixed surface receptor vary exposed cargo and compare AP1B use.
# Bound and pit each hold one ligand and receptor. Only pit retains
# clathrin. Count internal in receptor totals, cargo and arrived in ligand.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, arrived)}
