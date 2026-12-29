"""Human-GEM MAR02305. Ohno et al. PMC2973002 compared human
elongases in HEK293T membrane fractions including C18:1(n-9).
Use the PPAR-gamma dependent ELOVL3 pool for this conditional
branch. Oleoyl-CoA now competes with LPC acylation. One malonyl
condensation yields the C20 keto substrate of HSD17B12. Account
for both reductions and retain cis-11 through dehydration. Keep
the final cytosolic product separate from matrix oxidation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_elovl2 as er
from runs.contributions.l10_elovl5 import AdrenoylFormation
from runs.contributions.l06_scd5 import oleoyl
from runs.contributions.l10_pparg import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OleoylExtension(AdrenoylFormation):
    source = (
        "PMC2973002. Borrow dilute omega-3 extension rates "
        "at 1 U substrates and catalysts (1 T per step). Assume "
        "no isoform-specific channeling or enzyme saturation."
    )


keto, hydroxy, trans, product = (
    cell.stock(cytosol, label, U) for label in (
        "er_oxo3_monoene_c20_n9_coa", "er_hydroxy3r_monoene_c20_n9_coa",
        "er_trans2_diene_c20_n9_coa", "cis_11_eicosenoyl_coa",
    )
)
parts: tuple[Component, ...] = (
    OleoylExtension(elongase=enzyme, reductase=er.tecr, chain=oleoyl,
                      extender=er.malonyl, keto=keto, free=er.coa, co2=er.gas,
                      trans=trans, product=product, donor=er.nadph, spent=er.nadp),
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2,
                             reduced=er.nadph, oxidized=er.nadp, keto=keto,
                             hydroxy=hydroxy, enoyl=trans).named("elovl3_middle_c20_n9"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (keto, hydroxy, trans, product)}
