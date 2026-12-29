"""O95390. PMC1168807 supports BMP1-dependent latent GDF11
processing. PMID 12414726 and PMC8109099 motivate ActRIIA and
ALK4 in a compatible receiving cell. Transfer direction, not the
relative strength of alternative type I or II receptors. Assume
mature dimer becomes accessible upon prodomain cleavage and
omit extracellular antagonists in this comparison.

Vary BMP1 with matching latent GDF11 and mature activin A.
Compare activin capture and SMAD2 output. Count one GDF11 dimer
per assembly, two prodomain equivalents before release, one
type II pair once captured and one ALK4 pair once recruited.
Priming and each SMAD2 completion both cost two ATP.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_acvr1c import two
from runs.contributions.l12_mstn import LigandRelease, AlkFourSignal, bmp1, one, smad2, dual, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GdfElevenRelease(LigandRelease):
    source = (
        "Borrow myostatin 2 T processing at unit BMP1 with two "
        "prodomain fragment sets and 1 T unit receptor encounters. "
        "No prodomain return. Buffer water."
    )


latent, ligand, fragments, captured, poised, active = states = tuple(cell.stock(cytosol, name, U) for name in (
    "extracellular_latent_gdf11", "extracellular_gdf11_dimer", "gdf11_prodomain_fragments",
    "gdf11_actriia", "gdf11_actriia_alk4", "gdf11_actriia_alk4_p",
))
parts: tuple[Component, ...] = (
    GdfElevenRelease(protease=bmp1, latent=latent, ligand=ligand, fragments=fragments,
                     type_two=two, captured=captured, type_one=one, poised=poised),
    AlkFourSignal(poised=poised, active=active, substrate=smad2, product=dual,
                  donor=atp_c, spent=adp_c).named("gdf11_alk4_signal"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
