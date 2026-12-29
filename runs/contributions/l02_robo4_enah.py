"""UPB-Q8N8S7-Q8WZ75. Surface ROBO4 holds Mena, taking it from the
adaptors that put it on barbed ends.

PMID 12941633 (Park et al. 2003, Dev Biol): Robo4 is expressed in
vascular endothelium, is the only Robo family member in primary
endothelial cells, inhibits migration in a heterologous system, and
immunoprecipitation indicates that Robo4 binds Mena, a known
effector of Robo-Slit signalling. The other two records are about
Mena's other ligands: PMID 15469846 is the RIAM paper used by
l02_riam_enah, and PMID 17686488 is the FE65 WW domain structure on
Mena polyproline peptides, neither about ROBO4.

Coded here: one surface ROBO4 occupies one Mena EVH1 unit from the
single pool l12_tes owns and shares, using that module's own contact
class and rates. A Mena on ROBO4 is not available to lamellipodin in
l01_enah or to RIAM in l02_riam_enah for barbed-end growth, nor to
testin or the vinculin tether, so ROBO4 supply lowers elongation on
both adaptors without touching actin itself.

Not coded: the Slit arm. The same paper reports ROBO4 binding Slit,
which would withdraw the free SLIT2 of l01_robo1, but later work
disputes a direct interaction and reports UNC5B as the ROBO4 partner
(Koch et al. 2011, Dev Cell 20:33). The contact is therefore left
out rather than asserted, and whether Slit changes Mena binding was
never tested; the two would be independent here. The reported
inhibition of endothelial migration is not attributed to this
contact: the paper shows the binding and the phenotype separately,
and migration is not a stock. The co-immunoprecipitation gives no
affinity, so the rates are the borrowed ones. ROBO4 is absent by
default, so no existing route changes without it.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tes import MenaContact, mena
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Robo4Mena(MenaContact):
    source = (
        "PMID 12941633 co-immunoprecipitation. One accessible EVH1 "
        "unit per surface ROBO4, with the 1/(U T) association and 2 T "
        "residence l12_tes assumes for its own Mena contacts. Assume "
        "occupancy excludes the other ligands, as that module does."
    )


robo4 = cell.stock(cytosol, "surface_robo4", U)
held = cell.stock(cytosol, "surface_robo4_mena", U)
parts: tuple[Component, ...] = (
    Access(pool=robo4).named("l02_robo4_surface_access"),
    Robo4Mena(scaffold=mena, partner=robo4, assembled=held).named("l02_robo4_mena_contact"),
    synthesis(robo4, 0 * U / T, source="Conditional endothelial ROBO4 at the surface. Assumed."),
    degradation(robo4, 0.05 / T, source="Assume a 20 T surface lifetime. Not measured."),
)
# Held counts one ROBO4 and one Mena EVH1 unit. Vary ROBO4 at matched
# lamellipodin and RIAM and compare Mena on either adaptor.
start: dict[Stock, Quantity] = {robo4: 0 * U, held: 0 * U}
