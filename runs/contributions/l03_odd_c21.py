"""Human-GEM MAR03173. Start at the C21 keto thioester so
there is no extrapolation of VLCAD entry beyond the C14-C20
range in GeneReviews NBK6816. Borrow the C17 coefficients
for the saturated C19 round and HADHB thiolysis at C21.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_odd_chain import OddEntry, LongHydroxyTransfer, LongSplit, sites, vlcad, chains
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


keto21, c19, enoyl, hydroxy, keto = (
    cell.stock(matrix, name, U) for name in (
        "oxo_3_c21_coa", "nonadecanoyl_coa", "trans_2_enoyl_c19_coa",
        "hydroxy_3s_c19_coa", "oxo_3_c19_coa",
    )
)
parts: tuple[Component, ...] = (
    LongSplit(enzyme=sites, c8=keto21, free=ref.coa, c6=c19,
              c2=ref.acetyl_coa).named("odd_c21_split"),
    OddEntry(active=vlcad, donor=c19, enoyl=enoyl, oxidized=ref.oxidized,
             radical=ref.radical).named("odd_c19_entry"),
    LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                        nad=ref.nad, nadh=ref.nadh).named("odd_c19_middle"),
    LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=chains[17],
              c2=ref.acetyl_coa).named("odd_c19_split"),
)
# One C21 keto pulse to C17 requires two free CoA but just one NAD+
# and two oxidized ETF. Complete oxidation yields nine C2 and one C3.
start: dict[Stock, Quantity] = {s: 0 * U for s in (keto21, c19, enoyl, hydroxy, keto)}
