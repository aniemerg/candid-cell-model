"""Human-GEM 2.2.0 MAR05405 (CC BY 4.0), PMID 11514237.
Use l10_dpa_perox C22 product. Keep four distal cis bonds through
DECR2 and ECI2, yielding arachidonoyl-CoA in this compartment.
At fixed 24:5 n-6 supply compare NADPH remaining for C20 n-6
reduction across DECR2 levels. C22 to C20 releases one C2 ester,
peroxide and NADH for one CoA, O2, NAD+ and NADPH to NADP+.
Borrow the dilute C20 auxiliary coefficients at C22.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l10_decr2_n6 import polyene_turn, px
from runs.contributions.l10_dpa_perox import dpa
from runs.nuclear_inventory import cell


c20, conjugated, three, two, hydroxy, keto = states = tuple(
    cell.stock(px.peroxisome, name, U) for name in (
        "arachidonoyl_coa", "trans_2_cis_4_7_10_13_16_c22_coa",
        "trans_3_cis_7_10_13_16_c22_coa", "trans_2_cis_7_10_13_16_c22_coa",
        "hydroxy_3r_cis_7_10_13_16_c22_coa", "oxo_3_cis_7_10_13_16_c22_coa",
    )
)
parts: tuple[Component, ...] = polyene_turn("px_c22_n6", dpa, *states)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
