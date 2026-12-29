"""MAR00149. PMC5806126 human FADS work describes the n-9 route.
Select delta-6 first. Keep C18 cis-6,9 separate from linoleoyl-CoA
and C20 cis-8,11 separate from the delta-7,11 isomer. Each complete
route to cis-5,8,11 requires two NADH, two O2 and one elongation
(two NADPH, one malonyl, release of one CoA and one CO2). Compare
oleoyl use by CPT1 and malonyl use by FASN at matched SCD flux.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l10_dgla as er
from runs.contributions.l01_fads1 import fads1
from runs.contributions.l06_scd5 import oleoyl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OmegaNineDesaturation(er.LinoleoylDesaturation):
    source = (
        "PMC5806126. Assume minor delta-6 entry at one hundredth "
        "the dilute linoleate coefficient and unit-input 1/T later "
        "steps as in omega-3 elongation. No fitted substrate fractions. "
        "Assume rapid b5 reduction and buffered water and protons."
    )


diene, keto, hydroxy, trans, longer, mead = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "cis_6_9_octadecadienoyl_coa", "er_3_oxo_c20_2_n9_coa",
        "er_3r_hydroxy_c20_2_n9_coa", "er_trans2_c20_3_n9_coa",
        "cis_8_11_eicosadienoyl_coa", "mead_acyl_coa",
    )
)
parts: tuple[Component, ...] = (
    OmegaNineDesaturation(sites=er.fads2, substrate=oleoyl, product=diene,
                          donor=er.nadh, spent=er.nad, oxidant=er.oxygen,
                          rate=0.01 / (U * U * U * T)).named("n9_delta6"),
    er.AdrenoylFormation(elongase=er.active, reductase=er.tecr, chain=diene,
                         extender=er.malonyl, keto=keto, free=er.coa, co2=er.gas,
                         trans=trans, product=longer, donor=er.nadph,
                         spent=er.nadp).named("n9_diene_outer"),
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph,
                             oxidized=er.nadp, keto=keto, hydroxy=hydroxy,
                             enoyl=trans).named("n9_diene_middle"),
    OmegaNineDesaturation(sites=fads1, substrate=longer, product=mead,
                          donor=er.nadh, spent=er.nad, oxidant=er.oxygen).named("n9_delta5"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
