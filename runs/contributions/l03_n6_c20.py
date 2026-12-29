"""MAR03446 Q16698. Begin at 2E,4Z,8Z,11Z,14Z C20 ester.
Use the 3E product of mitochondrial DECR1 (EC 1.3.1.124).
Retain the distal 8Z,11Z,14Z bonds during ECI1 rearrangement.
Borrow C16 triene reduction and C20 monoene hydration rates.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref, l03_decr1 as red
from runs.contributions.l03_gamma_linolenate import c18
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


conjugated, three, two, hydroxy, keto = (
    cell.stock(matrix, name, U) for name in (
        "trans_2_cis_4_8_11_14_c20_coa", "trans_3_cis_8_11_14_c20_coa",
        "trans_2_cis_8_11_14_c20_coa", "hydroxy_3s_cis_8_11_14_c20_coa",
        "oxo_3_cis_8_11_14_c20_coa",
    )
)
parts: tuple[Component, ...] = (
    red.DieneReturn(reductase=red.active, isomerase=red.eci1, diene=conjugated,
                    three=three, two=two, donor=red.nadph, spent=red.nadp).named("n6_c20_return"),
    LongHydroxyTransfer(enzyme=sites, enoyl=two, hydroxy=hydroxy, keto=keto,
                        nad=ref.nad, nadh=ref.nadh).named("hadha_n6_c20"),
    LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=c18,
              c2=ref.acetyl_coa).named("hadhb_n6_c20"),
)
# Net C20 to C18 draws one NADPH and one free CoA, yielding one
# NADH and one acetyl-CoA. The downstream C16 branch needs NADPH again.
start: dict[Stock, Quantity] = {s: 0 * U for s in (conjugated, three, two, hydroxy, keto)}
