"""PMID 22155034 osteoblast-lineage assays. Ectodomain evidence
implicates ActRIIA and ALK4 in BMP3b signaling. Select SMAD2
from the observed SMAD2/3 response. Allow competition with BMP2
for ActRIIA without imposing direct inhibition of SMAD1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_activin_a import ActivinAAssembly, AlkFourSignal, two, one, smad2, dual, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GdfTenAssembly(ActivinAAssembly):
    source = "Assume activin A order and 1 T unit encounters with stable capture over the pulse."


ligand, captured, poised, active = states = tuple(cell.stock(cytosol, name, U) for name in (
    "extracellular_gdf10_dimer", "gdf10_actriia", "gdf10_actriia_alk4", "gdf10_actriia_alk4_p",
))
parts: tuple[Component, ...] = (
    GdfTenAssembly(ligand=ligand, second=two, first=one, captured=captured, poised=poised),
    AlkFourSignal(poised=poised, active=active, substrate=smad2, product=dual,
                  donor=atp_c, spent=adp_c).named("gdf10_signal"),
)
# Vary mature GDF10 at fixed ActRIIA and BMP2. One ligand per state,
# one type II pair from capture and one ALK4 pair from recruitment.
# Count two activation marks per active unit and two per SMAD2.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
