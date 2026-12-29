"""P0CG37 R-HSA-1181327. Compare free CRIPTO and SMAD2
phosphorylation across conditional membrane CFC1 inputs at matched
NODAL. Each pair holds two CFC1 and one ALK4 pair. Assembled adds
one ACVR2A pair, poised adds one NODAL dimer, active retains two
activation phosphates. No signaling from shed coreceptor.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l02_nodal as ref
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CrypticPresentation(ref.NodalPresentation):
    source = (
        "PMID 12052855 and human Reactome R-HSA-1181327. "
        "Select membrane GPI-anchored CFC1 in a competent receptor "
        "assembly only. PMC5354514 soluble ligand selectivity cautions "
        "against assigning an isolated NODAL affinity. Borrow CRIPTO "
        "unit-input assembly times of 1 T and 2 T residence before "
        "ActRIIA capture as an equal-rate comparison."
    )


free, pair, assembled, poised, active = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_gpi_cfc1", "cfc1_alk4_pairs", "cfc1_alk4_actriia",
    "nodal_cfc1_alk4_actriia", "nodal_cfc1_alk4_actriia_p",
))
parts: tuple[Component, ...] = (
    CrypticPresentation(helper=free, kinase=ref.one, pair=pair, assembled=assembled,
                        ligand=ref.ligand, poised=poised),
    ref.SkaPairing(first=pair, second=ref.two, pair=assembled).named("cfc1_actriia_recruit"),
    ref.AlkFourSignal(poised=poised, active=active, substrate=ref.smad2, product=ref.dual,
                      donor=ref.atp_c, spent=ref.adp_c).named("nodal_cfc1_signal"),
    Access(pool=ref.ligand).named("external_nodal_access"),
    Access(pool=pair).named("cfc1_alk4_access"),
    Access(pool=assembled).named("cfc1_complex_access"),
    # Owner policy for free CFC1, taken by ALK4 pairing here and by LEFTY in l05_lefty1_cfc1.
    Access(pool=free).named("surface_cfc1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
