"""MAR05306. Select 3E from Q16698 DECR1. Keep 7Z,10Z,13Z
through P42126 rearrangement. PMID 10832093 human LCAD accepts
4Z,7Z,10Z C16. Extrapolate to the extra distal 13Z bond only with
the existing optional LCAD cohort. Rejoin alpha-linolenate oxidation.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref, l03_decr1 as red
from runs.contributions.l03_n3_c16 import c16_enoyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


c16, conjugated, three = (
    cell.stock(matrix, name, U) for name in (
        "cis_4_7_10_13_hexadecatetraenoyl_coa", "trans_2_cis_4_7_10_13_c16_coa",
        "trans_3_cis_7_10_13_c16_coa",
    )
)
# Borrow n-6 C16 dilute coefficients. This entry gives two ETF
# radicals and spends an extra NADPH to reach the same 2E product.
parts: tuple[Component, ...] = (
    red.LcadEntry(active=red.lcad, donor=c16, enoyl=conjugated,
                  oxidized=ref.oxidized, radical=ref.radical).named("lcad_n3_tetraene"),
    red.DieneReturn(reductase=red.active, isomerase=red.eci1, diene=conjugated,
                    three=three, two=c16_enoyl, donor=red.nadph,
                    spent=red.nadp).named("n3_c16_diene_return"),
)
start: dict[Stock, Quantity] = {c16: 0 * U, conjugated: 0 * U, three: 0 * U}
