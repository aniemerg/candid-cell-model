"""Human-GEM MAR03118. Select saturated matrix stearoyl-CoA.
VLCAD (P49748) supplies trans-2-enoyl-CoA. Reuse the HADHA
hydration and oxidation pair and HADHB thiolysis on the same
assembled site inventory as C16. No duplicate FADH2 release.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites
from runs.contributions.l03_slc25a20 import acyl_m, vlcad
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class StearoylEntry(ref.ETFReduction):
    source = (
        "Assume the C16 VLCAD dilute coefficient with two one-electron "
        "ETF acceptors per transfer. No C18 preference fitted."
    )


c18, enoyl, hydroxy, keto = (
    cell.stock(matrix, name, U) for name in (
        "stearoyl_coa", "trans_2_octadecenoyl_coa", "hydroxy_c18_coa_3s", "oxo_c18_coa_3",
    )
)
parts: tuple[Component, ...] = (
    StearoylEntry(active=vlcad, donor=c18, enoyl=enoyl, oxidized=ref.oxidized, radical=ref.radical),
    LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy,
                        keto=keto, nad=ref.nad, nadh=ref.nadh).named("matrix_c18_middle"),
    LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=acyl_m, c2=ref.acetyl_coa).named("hadhb_c18"),
)
# C18 plus one free CoA gives C16 and C2. Compare C16 oxidation
# against reverse CPT2 at matched matrix carnitine and ETF supply.
start: dict[Stock, Quantity] = {s: 0 * U for s in (c18, enoyl, hydroxy, keto)}
