"""Human-GEM MAR02315. Ohno et al. PMC2973002 report human
ELOVL1 activity towards monounsaturated C20 and C22 acyl-CoA.
Extend the ER cis-11 C20 product from ELOVL3. Carry the n-9
double bond to cis-13 while TECR selectively removes trans-2.
Avoid pooling the 3-oxo intermediate with matrix beta oxidation.

At equal PPAR-gamma activity vary ELOVL1 and compare C18:1
diversion and FASN malonyl availability. Account for one C20 plus
one C3 giving C22 plus CO2, two CoA groups, and two NADPH spent.
Buffer protons and water. Assume dilute combined elongase loads.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_gondoate import OleoylExtension, er, product as c20
from runs.contributions.l05_elovl1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


keto, hydroxy, trans, c22 = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "er_oxo3_monoene_c22_n9_coa", "er_hydroxy3r_monoene_c22_n9_coa",
        "er_trans2_diene_c22_n9_coa", "cis_13_docosenoyl_coa",
    )
)
parts: tuple[Component, ...] = (
    OleoylExtension(elongase=active, reductase=er.tecr, chain=c20,
                    extender=er.malonyl, keto=keto, free=er.coa, co2=er.gas,
                    trans=trans, product=c22, donor=er.nadph, spent=er.nadp).named("elovl1_c22_n9"),
    er.ElongationMiddleSteps(reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph,
                             oxidized=er.nadp, keto=keto, hydroxy=hydroxy,
                             enoyl=trans).named("elovl1_middle_c22_n9"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
