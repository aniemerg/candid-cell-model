"""MAR02537 RHEA:39444. With an optional ER alpha-linolenoyl-CoA
pulse compare FADS1 input and delivery to ELOVL2. Keep the two C20:3
isomers separate. Count 18+3 carbons as C20 plus CO2. Consume two
NADPH per extension then one NADH and O2 per desaturation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_fads1 import fads1
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_fasn import malonyl
from runs.contributions.l02_hacd1 import tecr
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_dgla import LinoleoylDesaturation, fads2
from runs.contributions.l10_elovl2 import epa
from runs.contributions.l10_elovl5 import AdrenoylFormation, active
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l12_hsd17b12 import ElongationMiddleSteps, hsd, hacd2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OmegaThreeDesaturation(LinoleoylDesaturation):
    source = (
        "PMID 29556240 human PBMC tracer supports elongation before "
        "delta-8 desaturation to 20:4n-3. Assume ELOVL5, FADS2 then "
        "FADS1 for delta-5 to EPA. Borrow l10_dgla unit-input 1/T "
        "coefficients under dilute occupancy, implicitly coupling b5 "
        "reduction. Exclude parallel delta-6 entry for this comparison."
    )


ala, keto, hydroxy, trans, triene, tetraene = (
    cell.stock(cytosol, name, U) for name in (
        "alpha_linolenoyl_coa", "er_3_oxo_c20_3_n3_coa", "er_3r_hydroxy_c20_3_n3_coa",
        "er_trans2_c20_4_n3_coa", "er_c20_3_n3_coa", "er_c20_4_n3_coa",
    )
)
outer = AdrenoylFormation(elongase=active, reductase=tecr, chain=ala, extender=malonyl,
                          keto=keto, free=coa, co2=gas, trans=trans, product=triene,
                          donor=nadph, spent=nadp).named("c20_3_n3_outer")
middle = ElongationMiddleSteps(reductase=hsd, dehydratase=hacd2, reduced=nadph, oxidized=nadp,
                               keto=keto, hydroxy=hydroxy, enoyl=trans).named("c20_3_n3_middle")
parts: tuple[Component, ...] = (
    outer, middle,
    OmegaThreeDesaturation(sites=fads2, substrate=triene, product=tetraene,
                           donor=nadh, spent=nad, oxidant=oxygen).named("n3_delta8"),
    OmegaThreeDesaturation(sites=fads1, substrate=tetraene, product=epa,
                           donor=nadh, spent=nad, oxidant=oxygen).named("n3_delta5"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ala, keto, hydroxy, trans, triene, tetraene)}
