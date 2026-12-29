"""MAR00747 ends at 22:4n6 in l10_elovl5. Resolve its next use.
PMID 12371743 human ELOVL2 expressed in yeast supports conversion
of 22:4n6 to 24:4n6. Preserve four cis bonds (now 9,12,15,18).
Use the existing four-step chemistry instead of including additional
oxygen demand from the GEM lump. Per completed extension count one
extra malonyl-CoA, two NADPH, one CO2 and one returned free CoA.
Follow changes to omega-3 extension under limited shared malonyl supply.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_elovl2 as er
from runs.contributions.l10_elovl5 import AdrenoylFormation, product as adrenoyl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OmegaSixExtension(AdrenoylFormation):
    source = (
        "PMID 12371743. Borrow dilute omega-3 extension rates "
        "at 1 U substrates and catalysts (1 T per step). Assume "
        "no isoform-specific channeling or enzyme saturation."
    )


keto, hydroxy, trans, product = (
    cell.stock(cytosol, label, U) for label in (
        "er_oxo3_tetraene_c24_n6_coa", "er_hydroxy3r_tetraene_c24_n6_coa",
        "er_trans2_pentaene_c24_n6_coa", "tetracosatetraenoyl_n6_coa",
    )
)
parts: tuple[Component, ...] = (
    OmegaSixExtension(elongase=er.active, reductase=er.tecr, chain=adrenoyl,
                      extender=er.malonyl, keto=keto, free=er.coa, co2=er.gas,
                      trans=trans, product=product, donor=er.nadph, spent=er.nadp),
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2,
                             reduced=er.nadph, oxidized=er.nadp, keto=keto,
                             hydroxy=hydroxy, enoyl=trans).named("elovl2_middle_c24_n6"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (keto, hydroxy, trans, product)}
