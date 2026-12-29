"""MAR05383. Assume mitochondrial n-6 DPA can follow the
same 4Z-dependent pathway as DHA (human LCAD evidence in
PMID 10832093 concerns DHA). Begin with matrix ester only.
Select DECR1-derived 3E for the ECI1 step. Product is
arachidonoyl-CoA with 5Z,8Z,11Z,14Z geometry.
"""

from runs.contributions.l03_arachidonoyl import c20
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref, l03_decr1 as red
from runs.contributions.l03_long_chain import LcadEntry, LongHydroxyTransfer, LongSplit, lcad, sites
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class DPAn6Entry(LcadEntry):
    source = (
        "Use the same illustrative dilute 0.2/(U² T) ETF transfer "
        "law as C14. Borrow C10 DECR1 and ECI1 coefficients and "
        "C16 HADHA/B processing, assuming retention of all bonds "
        "distal to 4Z and an initial 3E product after reduction."
    )


dpa_n6, conjugated, three, two, hydroxy, keto = (
    cell.stock(matrix, name, U) for name in (
        "docosapentaenoyl_n6_coa", "trans_2_cis_4_7_10_13_16_c22_coa",
        "trans_3_cis_7_10_13_16_c22_coa", "trans_2_cis_7_10_13_16_c22_coa",
        "hydroxy_3s_cis_7_10_13_16_c22_coa", "oxo_3_cis_7_10_13_16_c22_coa",
    )
)
parts: tuple[Component, ...] = (
    DPAn6Entry(active=lcad, donor=dpa_n6, enoyl=conjugated, oxidized=ref.oxidized, radical=ref.radical),
    red.DieneReturn(reductase=red.active, isomerase=red.eci1, diene=conjugated, three=three,
                    two=two, donor=red.nadph, spent=red.nadp).named("decr1_dpa_n6"),
    LongHydroxyTransfer(enzyme=sites, enoyl=two, hydroxy=hydroxy, keto=keto,
                        nad=ref.nad, nadh=ref.nadh).named("hadha_dpa_n6"),
    LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=c20, c2=ref.acetyl_coa).named("hadhb_dpa_n6"),
)
# At equal n-6 DPA compare low matrix NADPH with ample supply.
# Reduction competes with C10 DECR1 for NADPH. One full turn
# gives C20 and C2, two ETF radicals and NADH per NADPH and CoA.
start: dict[Stock, Quantity] = {s: 0 * U for s in (dpa_n6, conjugated, three, two, hydroxy, keto)}
