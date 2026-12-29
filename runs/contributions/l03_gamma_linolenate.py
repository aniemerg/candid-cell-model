"""Human-GEM MAR03455. Retain reversible HADHB exchange on the
gamma-linolenate branch. NCBI Gene 1666 assigns mitochondrial
DECR1 a 3E product. Assume the C10 diene kinetics also approximate
this C16 conjugated pair with distal 7Z,10Z bonds. Assume VLCAD
entry at C18, LCAD at cis-4 by analogy with the C10 branch.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref, l03_decr1 as red
from runs.contributions.l03_cis8_split import ReverseThiolysis
from runs.contributions.l03_linoleate import c16_enoyl
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites, lcad
from runs.contributions.l03_oleate import OleateEntry, vlcad
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


c18, c16, conjugated, three = (
    cell.stock(matrix, name, U) for name in (
        "gamma_linolenoyl_coa", "cis_4_7_10_hexadecatrienoyl_coa",
        "trans_2_cis_4_7_10_c16_coa", "trans_3_cis_7_10_c16_coa",
    )
)

enoyl, hydroxy, keto = (
    cell.stock(matrix, f"{prefix}_cis_6_9_12_c18_coa", U)
    for prefix in ("trans_2", "hydroxy_3s", "oxo_3")
)
parts: tuple[Component, ...] = (
    OleateEntry(active=vlcad, donor=c18, enoyl=enoyl, oxidized=ref.oxidized,
                radical=ref.radical).named("gla_entry"),
    LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                        nad=ref.nad, nadh=ref.nadh).named("gla_hadha"),
    LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=c16, c2=ref.acetyl_coa).named("gla_split"),
    ReverseThiolysis(sites=sites, shorter=c16, acetyl=ref.acetyl_coa,
                     longer=keto, free=ref.coa).named("gla_condensation"),
    Access(pool=c16).named("gla_c16_access"),
    OleateEntry(active=lcad, donor=c16, enoyl=conjugated, oxidized=ref.oxidized,
                radical=ref.radical).named("gla_c16_entry"),
    red.DieneReturn(reductase=red.active, isomerase=red.eci1, diene=conjugated,
                    three=three, two=c16_enoyl, donor=red.nadph, spent=red.nadp).named("gla_return"),
)
# Compare with C18:2 at equal input. Each net passage to the shared
# trans-2 C16 costs one additional NADPH, preserving both distal bonds.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (c18, c16, conjugated, three, enoyl, hydroxy, keto)
}
