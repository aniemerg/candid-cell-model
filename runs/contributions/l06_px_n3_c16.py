"""Human-GEM 2.2.0 MAR05321 (CC BY 4.0), PMID 11514237.
Condition on a local 4Z,7Z,10Z,13Z C16 input. Keep the three
distal bonds during DECR2 reduction then shorten twice before
ECI2 redirects 3Z C12 into hydration. The first three turns
produce three acetyl esters and NADH but only two peroxide
and one NADP+. Compare residual NADPH for l06_px_n3_c10 at
matched C16 and varying shared DECR2. Assume l10_decr2_n6 and
l06_px_n6_c12 dilute rates apply across distal bond patterns.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_c26 import StraightChainHydration, dbp, dh, hyd, px, turn
from runs.contributions.l06_px_n6 import DieneShift, isomerase
from runs.contributions.l06_px_n6_c12 import ShiftedCleavage
from runs.contributions.l06_px_n3_c10 import c10
from runs.contributions.l10_decr2_n6 import polyene_turn
from runs.nuclear_inventory import cell


c16, c14, conjugated, three, two, hydroxy, keto, c12, trans, wet, oxo = states = tuple(
    cell.stock(px.peroxisome, name, U) for name in (
        "cis_4_7_10_13_hexadecatetraenoyl_coa", "cis_5_8_11_tetradecatrienoyl_coa",
        "trans_2_cis_4_7_10_13_c16_coa", "trans_3_cis_7_10_13_c16_coa",
        "trans_2_cis_7_10_13_c16_coa", "hydroxy_3r_cis_7_10_13_c16_coa",
        "oxo_3_cis_7_10_13_c16_coa", "cis_3_6_9_dodecatrienoyl_coa",
        "trans_2_cis_6_9_c12_coa", "hydroxy_3r_cis_6_9_c12_coa", "oxo_3_cis_6_9_c12_coa",
    )
)
first = polyene_turn("px_c16_n3", c16, c14, conjugated, three, two, hydroxy, keto)
second, i14 = turn("14_n3", c14, c12)
parts: tuple[Component, ...] = (
    *first, *second,
    DieneShift(cis=c12, enzyme=isomerase, common=trans).named("px_c12_n3_shift"),
    StraightChainHydration(full=dbp.active, hydratase=hyd, dehydrogenase=dh,
                           enoyl=trans, hydroxy=wet, keto=oxo, nad=dbp.nad,
                           nadh=dbp.nadh).named("px_c12_n3_middle"),
    ShiftedCleavage(enzyme=px.acaa1, oxo=oxo, free=px.coa, product=c10,
                    fragment=px.acetyl).named("px_c12_n3_split"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, *i14)}
