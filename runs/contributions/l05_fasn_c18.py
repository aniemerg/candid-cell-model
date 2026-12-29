"""Human-GEM MAR02323. doi:10.1152/ajpendo.00514.2013 discusses
predominantly palmitate and minor stearate from FASN. Assume human
first-chain C16-ACP can return to KS before thioesterase release.
Use a small 0.05/T return against 1/T release, about one extension
for twenty releases, an illustrative branch ratio. Keep ordinary
FASN and TE2-mediated C14 release unchanged.

At fixed priming vary NADPH and compare stearate entry into ACSL1
with palmitate supply. Each C18 route adds one malonyl, one CO2
release, one CoA return and two NADPH debits to the C16 balance.
Include these six occupied states in the FASN dimer count.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_acetyl_acp import FirstChainRound, FirstPalmitateRelease, fas, palmitoyl
from runs.contributions.l05_stearate import acid
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FirstStearateRelease(FirstPalmitateRelease):
    source = "Assume the C16 hydrolysis time of 1 T, buffered water, and direct free C18 release."


ks, loaded, keto, hydroxy, trans, saturated = states = tuple(
    cell.stock(cytosol, "first_fasn_" + key, U) for key in (
        "c16_ks", "c16_ks_malonyl_acp", "c18_oxo3_acp",
        "c18_3r_hydroxy_acp", "c18_trans2_acp", "c18_acp",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=palmitoyl).named("first_fasn_c16_choice"),
    FirstChainRound(prior=palmitoyl, ks=ks, loaded=loaded, keto=keto, hydroxy=hydroxy,
                    trans=trans, saturated=saturated, malonyl=fas.malonyl, coa=fas.coa,
                    gas=fas.gas, reduced=fas.nadph, oxidized=fas.nadp,
                    to_ks=0.05 / T).named("first_fasn_c18"),
    FirstStearateRelease(occupied=saturated, active=fas.active, acid=acid),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
