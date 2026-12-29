"""MAR05367. Select 3Z,6Z,9Z,12Z C18 from arachidonate
shortening. PMID 10832093 supports human LCAD with arachidonoyl-CoA.
Assume the carnitine route is available to the cytosolic FADS1 pool
and borrow the oleate transport rates for an illustrative fraction.
Keep LCAD conditional. No peroxisomal contribution inferred.

MAR05373 assigns this round to ACADVL. The same abstract reports
arachidonoyl-CoA as a poor VLCAD substrate, and rat VLCAD at 4% of
its saturated efficiency on the 5Z C14 ester. PMID 11580910 finds
VLCAD largely responsible for cis-5 intermediates in human
fibroblasts, where LCAD is scarce. So a weak VLCAD entry is added.
With LCAD at zero, matrix arachidonoyl-CoA otherwise had no exit but
return through CPT2.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref, l03_decr1 as red
from runs.contributions.l01_fads1 import acyl
from runs.contributions.l03_gamma_linolenate import enoyl as target
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites
from runs.contributions.l03_n3_c16 import TrieneOxidation
from runs.contributions.l03_oleate import vlcad
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oleoyl import ReversiblePair, carrier, carnitine, coa, cpt1, cpt2, cyt_coa, inner
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class WeakArachidonoylEntry(TrieneOxidation):
    source = (
        "PMID 10832093 abstract. Borrow the rat 4% VLCAD efficiency "
        "measured for 5Z C14:1 against C14:0 and apply it to the "
        "model VLCAD slope for 5Z,8Z,11Z,14Z C20:4. The paper calls "
        "the C20:4 ester a poor substrate; its own value was not read."
    )


outer = cell.stock(cytosol, "arachidonoylcarnitine", U)
ester, c20, enoyl, hydroxy, keto, cis = (
    cell.stock(matrix, name, U) for name in (
        "arachidonoylcarnitine", "arachidonoyl_coa", "trans_2_cis_5_8_11_14_c20_coa",
        "hydroxy_3s_cis_5_8_11_14_c20_coa", "oxo_3_cis_5_8_11_14_c20_coa",
        "cis_3_6_9_12_octadecatetraenoyl_coa",
    )
)
parts: tuple[Component, ...] = (
    ReversiblePair(sites=cpt1, left=acyl, cosubstrate=carnitine,
                   right=outer, coproduct=cyt_coa).named("cpt1_arachidonoyl"),
    ReversiblePair(sites=carrier, left=outer, cosubstrate=inner,
                   right=ester, coproduct=carnitine).named("cact_arachidonoyl"),
    ReversiblePair(sites=cpt2, left=ester, cosubstrate=coa,
                   right=c20, coproduct=inner).named("cpt2_arachidonoyl"),
    Access(pool=outer).named("outer_arachidonoylcarnitine_access"),
    Access(pool=ester).named("matrix_arachidonoylcarnitine_access"),
    Access(pool=c20).named("matrix_arachidonoyl_coa_access"),
    red.LcadEntry(active=red.lcad, donor=c20, enoyl=enoyl, oxidized=ref.oxidized,
                  radical=ref.radical).named("lcad_arachidonoyl"),
    WeakArachidonoylEntry(enzyme=vlcad, donor=c20, product=enoyl, etf=ref.oxidized,
                          radical=ref.radical).named("l03_vlcad_arachidonoyl"),
    LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                        nad=ref.nad, nadh=ref.nadh).named("hadha_arachidonoyl"),
    LongSplit(enzyme=sites, c8=keto, free=coa, c6=cis, c2=ref.acetyl_coa).named("hadhb_arachidonoyl"),
    red.EnoylIsomerization(enzyme=red.eci1, cis=cis, trans=target).named("eci1_arachidonoyl"),
)
# Each C20 diverted from ER acylation gives one C2 before ECI1.
# The C18 step bypasses its own dehydrogenation and two ETF reductions.
start: dict[Stock, Quantity] = {s: 0 * U for s in (outer, ester, c20, enoyl, hydroxy, keto, cis)}
