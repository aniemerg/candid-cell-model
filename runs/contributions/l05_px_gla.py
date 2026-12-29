"""Human-GEM MAR03471, Q9NUI1 EC 1.3.1.124. Retain model
reversibility but use the mammalian trans-3 DECR2 product as
in l10_decr2_n6. Shorten peroxisomal gamma-linolenoyl-CoA to
4Z,7Z,10Z C16. ACOX1 then gives the conjugated 2E,4Z substrate.
After reduction and ECI2 shift, cleavage yields the same 5Z,8Z
C14:2 ester as peroxisomal linoleate shortening.

At fixed C18:3 vary local IDH1 and compare PECR reduction with
ACAA1 delivery to CRAT. Count two acetyl esters, two peroxide,
two NADH and one net NADPH debit per C14 product. The first
turn borrows l06_c26 dilute straight-chain kinetics while the
original cis bonds remain distal. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_px_linoleate import c14, turn
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_decr2_n6 import c18, polyene_turn, red
from runs.nuclear_inventory import cell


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


c16, conjugated, three, two, hydroxy, keto = states = tuple(
    cell.stock(red.peroxisome, name, U) for name in (
        "cis_4_7_10_hexadecatrienoyl_coa", "trans_2_cis_4_7_10_c16_coa",
        "trans_3_cis_7_10_c16_coa", "trans_2_cis_7_10_c16_coa",
        "hydroxy_3r_cis_7_10_c16_coa", "oxo_3_cis_7_10_c16_coa",
    )
)
first, intermediates = turn("18_3_n6", c18, c16)
parts: tuple[Component, ...] = (
    *first,
    *polyene_turn("px_c16_n6", c16, c14, conjugated, three, two, hydroxy, keto),
    ReturnDiene(enzyme=red.decr2, three=three, conjugated=conjugated, nadp=red.nadp, nadph=red.nadph),
    Access(pool=three).named("px_c16_trans3_n6_access"),
    Access(pool=red.nadp).named("peroxisomal_nadp_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, *intermediates)}
