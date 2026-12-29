"""MAR02433. At equal linoleoyl input compare FADS2 and CPT1 use
of the C20 diene with this extension enabled or absent. One C20 plus
C3 malonyl thioester yields a C22 thioester, free CoA and CO2. Spend
two NADPH in distinct steps. Retain cis bonds shifted to 13 and 16.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_c20diene import diene
from runs.contributions import l10_dgla as er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DieneExtension(er.AdrenoylFormation):
    source = (
        "PMID 12371743 supports mammalian PUFA elongation. Select one "
        "Human-GEM candidate ELOVL5 by analogy to n-6 C20:4. Assume "
        "the same dilute 1/T unit-stock rates through TECR. Human C20:2 "
        "isoform preference unresolved. Reuse mature ER enzymes and "
        "cytosol-facing substrates, with protons and water buffered."
    )


keto, hydroxy, trans, product = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_3_oxo_c22_2_n6_coa", "er_3r_hydroxy_c22_2_n6_coa",
        "er_trans2_c22_3_n6_coa", "cis_13_16_docosadienoyl_coa",
    )
)
route = DieneExtension(elongase=er.active, reductase=er.tecr, chain=diene, extender=er.malonyl,
                       keto=keto, free=er.coa, co2=er.gas, trans=trans, product=product,
                       donor=er.nadph, spent=er.nadp)
parts: tuple[Component, ...] = (
    route,
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph,
                             oxidized=er.nadp, keto=keto, hydroxy=hydroxy,
                             enoyl=trans).named("n6_c22_diene_middle"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
