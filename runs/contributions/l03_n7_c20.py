"""Human-GEM MAR03243. Follow the n-7 C20 monoene at the
long end of the VLCAD range (GeneReviews NBK6816). Borrow
the n-9 C20 coefficients for a distal cis bond. Feed the
C18 product to both CPT2 and continued VLCAD oxidation.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_oleate as route
from runs.contributions import l03_acads as ref
from runs.contributions.l03_vaccenoyl import c18
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


c20, enoyl, hydroxy, keto = (
    cell.stock(matrix, name, U) for name in (
        "cis_13_eicosenoyl_coa", "trans_2_cis_13_c20_coa",
        "hydroxy_3s_cis_13_c20_coa", "oxo_3_cis_13_c20_coa",
    )
)
parts: tuple[Component, ...] = (
    route.OleateEntry(active=route.vlcad, donor=c20, enoyl=enoyl, oxidized=ref.oxidized,
                      radical=ref.radical).named("vlcad_n7_c20"),
    route.LongHydroxyTransfer(enzyme=route.sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                              nad=ref.nad, nadh=ref.nadh).named("hadha_n7_c20"),
    route.LongSplit(enzyme=route.sites, c8=keto, free=ref.coa, c6=c18,
                    c2=ref.acetyl_coa).named("hadhb_n7_c20"),
)
# Each C20 cycle yields acetyl-CoA and one 11Z C18 thioester.
# Reverse CPT2 can recover the CoA while retaining the C18 chain.
start: dict[Stock, Quantity] = {s: 0 * U for s in (c20, enoyl, hydroxy, keto)}
