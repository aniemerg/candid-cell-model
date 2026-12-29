"""MAR05083. Select the 2E,6Z,9Z triene after ECI1
rearrangement. The 4Z,7Z C10 product needs an additional
dehydrogenation and DECR1 reduction. Borrow the C10 cis-4
route in l03_decr1, assuming retention of the distal cis-7
bond. The product can enter MAR04984 directly.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref, l03_decr1 as red
from runs.contributions.l03_n3_c10 import c10_diene
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


cis, enoyl, hydroxy, keto, c10, triene, shifted = (
    cell.stock(matrix, name, U) for name in (
        "cis_3_6_9_dodecatrienoyl_coa", "trans_2_cis_6_9_c12_coa",
        "hydroxy_3s_cis_6_9_c12_coa", "oxo_3_cis_6_9_c12_coa",
        "cis_4_7_decadienoyl_coa", "trans_2_cis_4_7_c10_coa", "trans_3_cis_7_c10_coa",
    )
)
# Use the GEM ECHS1/HADH/ACAA2 choice. Assume dilute C10 rates
# apply at C12 and ignore selectivity for the distal double bond.
parts: tuple[Component, ...] = (
    red.EnoylIsomerization(enzyme=red.eci1, cis=cis, trans=enoyl).named("eci1_n3_c12"),
    ref.MediumChainOxidation(hydratase=ref.echs1, enzyme=ref.hadh, enoyl=enoyl,
                             hydroxy=hydroxy, keto=keto, oxidized=ref.nad,
                             reduced=ref.nadh).named("n3_c12_middle"),
    ref.C6Thiolysis(enzyme=ref.acaa2, c8=keto, free=ref.coa, c6=c10,
                    c2=ref.acetyl_coa).named("acaa2_n3_c12"),
    # MAR04978 P11310 specifies MCAD for the C10 diene. Borrow
    # saturated C10 efficiency without a measured distal-bond factor.
    # Retain conditional LCAD based on the cis-4 monoene (PMID 10832093).
    # Both use the same two ETF acceptors per turnover.
    Access(pool=c10).named("n3_c10_diene_access"),
    ref.C6Entry(active=ref.mcad, donor=c10, enoyl=triene, oxidized=ref.oxidized,
                radical=ref.radical).named("mcad_n3_c10_triene"),
    red.LcadEntry(active=red.lcad, donor=c10, enoyl=triene, oxidized=ref.oxidized,
                  radical=ref.radical).named("lcad_n3_c10"),
    red.DieneReturn(reductase=red.active, isomerase=red.eci1, diene=triene, three=shifted,
                    two=c10_diene, donor=red.nadph, spent=red.nadp).named("decr1_n3_c10"),
)
# Each C12 passing into C10 diene hydration gives one C2, one
# NADH and two ETF radicals, using one NADPH and one free CoA.
start: dict[Stock, Quantity] = {p: 0 * U for p in (cis, enoyl, hydroxy, keto, c10, triene, shifted)}
