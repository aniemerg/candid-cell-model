"""Human-GEM MAR03221. Follow only the mitochondrial keto
intermediate, leaving any peroxisomal partition unspecified.
PMID 10832093 supports VLCAD entry with distal double bonds.
Borrow C18:1 kinetics at C20:1 and HADHB cleavage at C22.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_oleate as route
from runs.contributions import l03_acads as ref
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


keto22, c20, enoyl, hydroxy, keto = (
    cell.stock(matrix, name, U) for name in (
        "oxo_3_cis_13_c22_coa", "cis_11_eicosenoyl_coa", "trans_2_cis_11_c20_coa",
        "hydroxy_3s_cis_11_c20_coa", "oxo_3_cis_11_c20_coa",
    )
)
parts: tuple[Component, ...] = (
    route.LongSplit(enzyme=route.sites, c8=keto22, free=ref.coa, c6=c20,
                    c2=ref.acetyl_coa).named("hadhb_n9_c22"),
    route.OleateEntry(active=route.vlcad, donor=c20, enoyl=enoyl, oxidized=ref.oxidized,
                      radical=ref.radical).named("vlcad_n9_c20"),
    route.LongHydroxyTransfer(enzyme=route.sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                              nad=ref.nad, nadh=ref.nadh).named("hadha_n9_c20"),
    route.LongSplit(enzyme=route.sites, c8=keto, free=ref.coa, c6=route.acyl,
                    c2=ref.acetyl_coa).named("hadhb_n9_c20"),
)
# C22 keto -> two C2 plus cis-9 C18. At limiting ETF the C20
# monoene can accumulate after the first CoA-dependent release.
start: dict[Stock, Quantity] = {s: 0 * U for s in (keto22, c20, enoyl, hydroxy, keto)}
