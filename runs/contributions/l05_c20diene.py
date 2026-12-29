"""MAR02768. J Lipid Res S0022-2275(20)30817-8 supports
mammalian 20:2n-6 delta-8 desaturation. Transfer this alternative
route to human sites. Elongate cis-9,12 before desaturation to
give cis-11,14 and ultimately the same DGLA as delta-6 first.
Borrow omega-3 dilute coefficients (1 T at unit inputs) and
oleoyl CPT1 reversibility. Follow outer carnitine partition only.
Count one malonyl and two NADPH per C20, one NADH and O2 only
on delta-8 completion. Carnitine capture frees one cytosolic CoA
and diverts the C20 from FADS1 delivery until reverse transfer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_dgla as er
from runs.contributions.l10_oleoyl import ReversiblePair, cpt1, carnitine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


keto, hydroxy, trans, diene, outer = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_3_oxo_c20_2_n6_coa", "er_3r_hydroxy_c20_2_n6_coa",
        "er_trans2_c20_3_n6_coa", "cis_11_14_eicosadienoyl_coa",
        "cis_11_14_eicosadienoylcarnitine",
    )
)
parts: tuple[Component, ...] = (
    er.AdrenoylFormation(elongase=er.active, reductase=er.tecr, chain=er.acyl,
                         extender=er.malonyl, keto=keto, free=er.coa, co2=er.gas,
                         trans=trans, product=diene, donor=er.nadph,
                         spent=er.nadp).named("n6_diene_outer"),
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph,
                             oxidized=er.nadp, keto=keto, hydroxy=hydroxy,
                             enoyl=trans).named("n6_diene_middle"),
    er.LinoleoylDesaturation(sites=er.fads2, substrate=diene, product=er.dgla,
                             donor=er.nadh, spent=er.nad, oxidant=er.oxygen).named("n6_delta8"),
    ReversiblePair(sites=cpt1, left=diene, cosubstrate=carnitine,
                   right=outer, coproduct=er.coa).named("cpt1_n6_diene"),
    er.Access(pool=diene).named("cis_11_14_eicosadienoyl_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
