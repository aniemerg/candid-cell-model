"""Human-GEM MAR01489. Select alpha-linolenoyl 9Z,12Z,15Z.
Borrow C18:1 transfer and VLCAD rates for a triene with remote
double bonds. One passage supplies the 7Z,10Z,13Z C16 pool
in l03_n3_c16. Start at the matrix face of CACT.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites
from runs.contributions.l03_oleate import OleateEntry, vlcad
from runs.contributions.l03_n3_c16 import c16
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oleoyl import ReversiblePair, cpt2, inner
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


ester, c18, enoyl, hydroxy, keto = (
    cell.stock(matrix, name, U) for name in (
        "alpha_linolenoylcarnitine", "alpha_linolenoyl_coa", "trans_2_cis_9_12_15_c18_coa",
        "hydroxy_3s_cis_9_12_15_c18_coa", "oxo_3_cis_9_12_15_c18_coa",
    )
)
parts: tuple[Component, ...] = (
    ReversiblePair(sites=cpt2, left=ester, cosubstrate=ref.coa,
                   right=c18, coproduct=inner).named("cpt2_alpha_linolenoyl"),
    Access(pool=c18).named("matrix_alpha_linolenoyl_access"),
    OleateEntry(active=vlcad, donor=c18, enoyl=enoyl, oxidized=ref.oxidized,
                radical=ref.radical).named("vlcad_n3_c18"),
    LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                        nad=ref.nad, nadh=ref.nadh).named("hadha_n3_c18"),
    LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=c16,
              c2=ref.acetyl_coa).named("hadhb_n3_c18"),
)
# Net ester -> C16 + acetyl costs two matrix CoA and releases
# one free carnitine for the other CACT exchanges.
start: dict[Stock, Quantity] = {s: 0 * U for s in (ester, c18, enoyl, hydroxy, keto)}
