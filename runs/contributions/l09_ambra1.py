"""One eligible nuclear cyclin D1 pulse in a G1/S comparison.

R03 CPX-2797 Description and 1:1:1:1 inferred roster. Human cell and
binding experiments in doi:10.1038/s41586-021-03445-y support recognition
of phosphorylated cyclin D1 by AMBRA1. Follow only this prephosphorylated
cohort. No cell-cycle transition or rate of phosphorylation is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_crbn as crl4, l09_spop as n, l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


receptor = cell.stock(nucleus, "available_ambra1", U)
active = cell.stock(nucleus, "crl4a_ambra1", U)
cyclin = cell.stock(nucleus, "phosphorylated_cyclin_d1", U)
tagged = cell.stock(nucleus, "tagged_cyclin_d1", U)
occupied = cell.stock(nucleus, "proteasome_cyclin_d1", U)
products = cell.stock(nucleus, "cyclin_d1_peptide_equivalents", U)
# Borrow the illustrative CRBN pathway times for assembly, tagging
# and disposal. Competition can delay MEIS2 tagging even before the two
# clients reach the same nuclear proteasome. No equality data are implied.
assembly = crl4.Assembly(
    scaffold=crl4.cul4a, adaptor=crl4.ddb1, receptor=receptor, active=active,
).named("assemble_crl4a_ambra1")
tagging = n.Tagging(
    ligase=active, donor=n.nuclear_donor, client=cyclin, tagged=tagged,
).named("tag_ccnd1")
delivery = Delivery(extracted=tagged, available=n.nuclear_slots, occupied=occupied).named("deliver_ccnd1")
processing = p.Process(bound=occupied, free=n.nuclear_slots, products=products).named("process_ccnd1")
parts: tuple[Component, ...] = (
    assembly, tagging, delivery, processing,
    degradation(active, 0.1 / T, source="Borrow assembled CRL4 lifetime of 10 T."),
)
# Matched AMBRA1/CRBN availability, no preassembled ligase or prior pulse.
start: dict[Stock, Quantity] = {
    receptor: 1 * U, active: 0 * U, cyclin: 0 * U, tagged: 0 * U,
    occupied: 0 * U, products: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=receptor).named("bl_l09_ambra1_receptor_access"),
)
