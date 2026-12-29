"""MAR05408. PMID 10832093 reports efficient DHA-CoA
dehydrogenation by human LCAD and poor activity of VLCAD.
Select LCAD. doi:10.1002/1873-3468.12368 supports DHA to EPA
in cultured human cells. The mitochondrial contribution is
uncertain. Select a conditional post-import DHA ester cohort,
separate from peroxisomal shortening. Keep bound FAD on LCAD.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref, l03_decr1 as red
from runs.contributions.l03_long_chain import LcadEntry, LongHydroxyTransfer, LongSplit, lcad, sites
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class DHAEntry(LcadEntry):
    source = (
        "Use the same illustrative dilute 0.2/(U² T) ETF transfer "
        "law as C14. Borrow C10 DECR1 and ECI1 coefficients and "
        "C16 HADHA/B processing, assuming retention of all bonds "
        "distal to 4Z and an initial 3E product after reduction."
    )


dha, conjugated, three, two, hydroxy, keto, epa = (
    cell.stock(matrix, name, U) for name in (
        "docosahexaenoyl_coa", "trans_2_cis_4_7_10_13_16_19_c22_coa",
        "trans_3_cis_7_10_13_16_19_c22_coa", "trans_2_cis_7_10_13_16_19_c22_coa",
        "hydroxy_3s_cis_7_10_13_16_19_c22_coa", "oxo_3_cis_7_10_13_16_19_c22_coa",
        "eicosapentaenoyl_coa",
    )
)
parts: tuple[Component, ...] = (
    DHAEntry(active=lcad, donor=dha, enoyl=conjugated, oxidized=ref.oxidized, radical=ref.radical),
    red.DieneReturn(reductase=red.active, isomerase=red.eci1, diene=conjugated, three=three,
                    two=two, donor=red.nadph, spent=red.nadp).named("decr1_dha"),
    LongHydroxyTransfer(enzyme=sites, enoyl=two, hydroxy=hydroxy, keto=keto,
                        nad=ref.nad, nadh=ref.nadh).named("hadha_dha"),
    LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=epa, c2=ref.acetyl_coa).named("hadhb_dha"),
)
# At equal DHA compare low matrix NADPH with ample supply.
# Reduction competes with C10 DECR1 for NADPH. One full turn
# gives C20 and C2, two ETF radicals and NADH per NADPH and CoA.
start: dict[Stock, Quantity] = {s: 0 * U for s in (dha, conjugated, three, two, hydroxy, keto, epa)}
