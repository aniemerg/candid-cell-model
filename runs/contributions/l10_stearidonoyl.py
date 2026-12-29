"""MAR02475. Compare two routes from alpha-linolenoyl-CoA to EPA.

Delta-6 first yields stearidonoyl-CoA (6Z,9Z,12Z,15Z). Extension
preserves those bonds at 8,11,14,17 and bypasses the C20:3 available
for carnitine transfer. At equal C20:4 production both orders require
one C18 plus one malonyl-CoA, two NADPH, one O2 and one NADH, returning
CO2 and free CoA. Use the preexisting delta-5 step for both routes.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_eicosatriene as er
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeltaSix(er.LinoleoylDesaturation):
    source = (
        "doi:10.1186/s12263-024-00747-4 Fig 1 human omega-3 pathway. "
        "Assume both routes accessible, unlike the isolated PBMC case. "
        "Borrow ER linoleoyl 1/T rate at unit inputs and ELOVL5 dilute "
        "extension coefficients. Set this activity to zero to isolate "
        "the elongation-first comparison. Buffer protons and water."
    )


sda, keto, hydroxy, trans = (
    cell.stock(cytosol, name, U) for name in (
        "stearidonoyl_coa", "er_3_oxo_c20_4_n3_coa", "er_3r_hydroxy_c20_4_n3_coa",
        "er_trans2_c20_5_n3_coa",
    )
)
entry = DeltaSix(sites=er.fads2, substrate=er.ala, product=sda, donor=er.nadh,
                 spent=er.nad, oxidant=er.oxygen)
parts: tuple[Component, ...] = (
    entry, Access(pool=er.ala).named("alpha_linolenoyl_access"),
    # Drawn by elongation here and by CPT1 in l03_stearidonoyl.
    Access(pool=sda).named("cytosolic_stearidonoyl_coa_access"),
    er.AdrenoylFormation(elongase=er.active, reductase=er.tecr, chain=sda, extender=er.malonyl,
                         keto=keto, free=er.coa, co2=er.gas, trans=trans, product=er.tetraene,
                         donor=er.nadph, spent=er.nadp).named("c20_4_n3_outer"),
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph,
                             oxidized=er.nadp, keto=keto, hydroxy=hydroxy,
                             enoyl=trans).named("c20_4_n3_middle"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sda, keto, hydroxy, trans)}
