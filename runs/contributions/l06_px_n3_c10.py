"""Human-GEM 2.2.0 MAR05017 (CC BY 4.0), PMID 11514237.
Model a peroxisomal 4Z,7Z C10 input after prior shortening.
Assume distal 7Z retained during 2E,4Z reduction and ECI2
shift as in l10_decr2_n6. Follow 5Z C8 separately from saturated
C8. Compare CRAT feed at matched diene and varying NADPH shared
with the C10 n-6 route. One C8 plus one C2 per turn consumes one
free CoA, O2, NADPH, NAD+ and yields peroxide, NADP+, NADH.
Use dilute l10_decr2_n6 rates without inferring chain preference.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l10_decr2_n6 import polyene_turn, px
from runs.nuclear_inventory import cell


c10, c8, diene, three, two, hydroxy, keto = states = tuple(
    cell.stock(px.peroxisome, name, U) for name in (
        "cis_4_7_decadienoyl_coa", "cis_5_octenoyl_coa", "trans_2_cis_4_7_c10_coa",
        "trans_3_cis_7_c10_coa", "trans_2_cis_7_c10_coa", "hydroxy_3r_cis_7_c10_coa",
        "oxo_3_cis_7_c10_coa",
    )
)
parts: tuple[Component, ...] = polyene_turn("px_c10_n3", *states)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
