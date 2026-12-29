"""Human-GEM MAR02613. Resolve the 9E ester separately from 9Z.
Assume direct shortening preserves the distal trans bond. Select
VLCAD at C14, MCAD below it by analogy with saturated chains.
P42126 PMID 26474213 supports trans-3 ECI1 activity. Borrow the
reduced trans-3 rate of l03_decr1 relative to cis-3.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l03_acads as ref, l03_oleate as long
from runs.contributions.l03_oleate_c14 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_etf import octenoyl
from runs.contributions.l10_oleoyl import ReversiblePair, cpt2, inner
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class TransReturn(Component):
    source = "Assume forward rearrangement under ECHS1 withdrawal."
    enzyme: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    position = flow(source=three, target=two, rate=activity * enzyme * three, publish_total=True)


ester, c14, c12, c10, c8 = (
    cell.stock(matrix, name, U) for name in (
        "trans_9_tetradecenoylcarnitine", "trans_9_tetradecenoyl_coa",
        "trans_7_dodecenoyl_coa", "trans_5_decenoyl_coa", "trans_3_octenoyl_coa",
    )
)
parts: tuple[Component, ...] = (
    ReversiblePair(sites=cpt2, left=ester, cosubstrate=ref.coa, right=c14,
                   coproduct=inner).named("cpt2_trans_n5_c14"),
    Access(pool=c14).named("trans_n5_c14_access"),
    TransReturn(enzyme=active, three=c8, two=octenoyl).named("eci1_trans_n5_c8"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ester, c14, c12, c10, c8)}
for size, donor, shorter in ((14, c14, c12), (12, c12, c10), (10, c10, c8)):
    enoyl, hydroxy, keto = (
        cell.stock(matrix, f"{prefix}_trans_{size - 5}_c{size}_coa", U)
        for prefix in ("trans_2", "hydroxy_3s", "oxo_3")
    )
    start.update({s: 0 * U for s in (enoyl, hydroxy, keto)})
    middle = (
        long.LongHydroxyTransfer(enzyme=long.sites, enoyl=enoyl, hydroxy=hydroxy,
                                 keto=keto, nad=ref.nad, nadh=ref.nadh)
        if size == 14 else
        ref.MediumChainOxidation(hydratase=ref.echs1, enzyme=ref.hadh, enoyl=enoyl,
                                 hydroxy=hydroxy, keto=keto, oxidized=ref.nad, reduced=ref.nadh)
    )
    split = long.LongSplit if size == 14 else ref.C6Thiolysis
    parts += (
        ref.ETFReduction(active=long.vlcad if size == 14 else ref.mcad, donor=donor,
                         enoyl=enoyl, oxidized=ref.oxidized, radical=ref.radical).named(f"trans_n5_c{size}_entry"),
        middle.named(f"trans_n5_c{size}_middle"),
        split(enzyme=long.sites if size == 14 else ref.acaa2, c8=keto, free=ref.coa,
              c6=shorter, c2=ref.acetyl_coa).named(f"trans_n5_c{size}_split"),
    )
# From ester to trans-2 C8 consume four CoA, yield three acetyl-CoA
# and one free carnitine. ECI1 bypasses the C8 ETF reduction.
