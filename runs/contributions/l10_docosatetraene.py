"""MAR02515. Both orders of C18 desaturation and extension supply
the C20:4 n-3 pool. Compare EPA delivery to ELOVL2 when a second
elongation precedes delta-5 desaturation. The cis-10,13,16,19 C22:4
product remains distinct from adrenoyl-CoA. Each complete extension
uses one malonyl-CoA and two NADPH, returning one CoA and one CO2.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_eicosatriene as er
from runs.contributions.l10_elovl2 import OmegaThreeExtension, active as elovl2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OmegaThreeTetraeneExtension(er.AdrenoylFormation):
    source = (
        "Q9NYP7. PMID 12371743 supports mammalian PUFA elongation. "
        "Use ELOVL5 among MAR02515 candidates by analogy to C20:4 n-6. "
        "Borrow dilute 1/T unit-input coefficients from that isomer "
        "without inferring relative specificity. Buffer water and H+."
    )


keto, hydroxy, trans, product = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_3_oxo_c22_4_n3_coa", "er_3r_hydroxy_c22_4_n3_coa",
        "er_trans2_c22_5_n3_coa", "docosatetraenoyl_n3_coa",
    )
)
route = OmegaThreeTetraeneExtension(
    elongase=er.active, reductase=er.tecr, chain=er.tetraene, extender=er.malonyl, keto=keto,
    free=er.coa, co2=er.gas, trans=trans, product=product, donor=er.nadph, spent=er.nadp,
)
# MAR02522. Transfer C22:4 n-6 ELOVL2 evidence (PMID 12371743)
# to the n-3 isomer at the same dilute scale. Compare competing DPA
# extension at matched malonyl supply. Two rounds cost four NADPH.
keto24, hydroxy24, trans24, c24 = long_states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_oxo3_tetraene_c24_n3_coa", "er_hydroxy3r_tetraene_c24_n3_coa",
        "er_trans2_pentaene_c24_n3_coa", "tetracosatetraenoyl_n3_coa",
    )
)
parts: tuple[Component, ...] = (
    route, Access(pool=er.tetraene).named("c20_4_n3_access"),
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph,
                             oxidized=er.nadp, keto=keto, hydroxy=hydroxy,
                             enoyl=trans).named("n3_c22_tetraene_middle"),
    OmegaThreeExtension(elongase=elovl2, reductase=er.tecr, chain=product,
                        extender=er.malonyl, keto=keto24, free=er.coa, co2=er.gas,
                        trans=trans24, product=c24, donor=er.nadph,
                        spent=er.nadp).named("n3_c24_tetraene_outer"),
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph,
                             oxidized=er.nadp, keto=keto24, hydroxy=hydroxy24,
                             enoyl=trans24).named("n3_c24_tetraene_middle"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states + long_states}
