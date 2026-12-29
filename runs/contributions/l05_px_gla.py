"""Human-GEM MAR03471, Q9NUI1 EC 1.3.1.124. Retain model
reversibility but use the mammalian trans-3 DECR2 product as
in l10_decr2_n6. Shorten peroxisomal gamma-linolenoyl-CoA to
4Z,7Z,10Z C16. ACOX1 then gives the conjugated 2E,4Z substrate.
After reduction and ECI2 shift, cleavage yields the same 5Z,8Z
C14:2 ester as peroxisomal linoleate shortening.

At fixed C18:3 vary local IDH1 and compare PECR reduction with
ACAA1 delivery to CRAT. Count two acetyl esters, two peroxide after full flavin recovery without backflux,
two NADH and one net NADPH debit per C14 product. The first
turn borrows l06_c26 dilute straight-chain kinetics while the
original cis bonds remain distal. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_px_linoleate import c14
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_decr2_n6 import TransThreeShift, red
from runs.contributions.l06_px_n7 import px, ref, full_red, cut_red, MonoeneSplit
from runs.contributions.l10_perox_gla import c16
from runs.nuclear_inventory import cell


class PolyeneOxidation(Component):
    source = (
        "MAR03470 Q15067. Use the same 1/(U T) flavin transfer as "
        "l06_px_n7 under dilute loading. Its reset alone owns O2 use. "
        "Compare n7 oxidation as oxygen falls at fixed n6 supply. "
        "Count reduced sites with peroxide and any reverse n7 transfers."
    )
    ready: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(rate=activity * ready * ester,
                    per_cycle=[move(1, ready, reduced), move(1, ester, trans)], publish_extent=True)



class ReturnDiene(Component):
    source = (
        "Assume one tenth the l01_decr2 dilute coefficient for the "
        "reverse sensitivity term. No measured equilibrium or claim of "
        "appreciable backflux under physiological cofactor ratios."
    )
    enzyme: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    conjugated: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    reverse = cycle(rate=activity * enzyme * three * nadp,
                    per_cycle=[move(1, three, conjugated), move(1, nadp, nadph)], publish_extent=True)


conjugated, three, two, hydroxy, keto = states = tuple(
    cell.stock(red.peroxisome, name, U) for name in (
        "trans_2_cis_4_7_10_c16_coa",
        "trans_3_cis_7_10_c16_coa", "trans_2_cis_7_10_c16_coa",
        "hydroxy_3r_cis_7_10_c16_coa", "oxo_3_cis_7_10_c16_coa",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=c16).named("px_c16_3_n6_access"),
    PolyeneOxidation(ready=px.acox1, reduced=full_red, ester=c16, trans=conjugated).named("px_c16_n6_full"),
    PolyeneOxidation(ready=px.processed, reduced=cut_red, ester=c16, trans=conjugated).named("px_c16_n6_cut"),
    red.DieneReduction(enzyme=red.decr2, diene=conjugated, donor=red.nadph, spent=red.nadp,
                       intermediate=three).named("px_c16_n6_reduce"),
    TransThreeShift(cis=three, enzyme=red.isomerase, common=two).named("px_c16_n6_shift"),
    ref.StraightChainHydration(full=ref.dbp.active, hydratase=ref.hyd, dehydrogenase=ref.dh,
                               enoyl=two, hydroxy=hydroxy, keto=keto, nad=ref.dbp.nad,
                               nadh=ref.dbp.nadh).named("px_c16_n6_middle"),
    MonoeneSplit(enzyme=px.acaa1, keto=keto, free=px.coa, c2=px.acetyl, shorter=c14).named("px_c16_n6_split"),
    ReturnDiene(enzyme=red.decr2, three=three, conjugated=conjugated, nadp=red.nadp, nadph=red.nadph),
    Access(pool=three).named("px_c16_trans3_n6_access"),
    Access(pool=red.nadp).named("peroxisomal_nadp_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
