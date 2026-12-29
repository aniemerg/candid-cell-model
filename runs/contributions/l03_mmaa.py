"""Q8IVH4, PMC10356863 and Allosteric Regulation of Oligomerization
by a B12 Trafficking G-Protein (2019). Distinguish GTP hydrolysis
during cob(II)alamin off-loading from l03_mmut delivery of already
adenosylated cofactor. The 42 and 330 micromolar GTP Km entries
(PMIDs 28497574 and 20876572) concern GTPase assays. MMUT stimulates
hydrolysis. Neither measures the complete repair reaction.

R-HSA-3159272, two MMAA with two MMUT and adenosylcobalamin
(Reactome release 99, propionyl-CoA catabolism). The activity that
depends on this assembly is the mutase itself. During turnover the
cofactor radical pair is occasionally lost, leaving cob(II)alamin on
an inactive site. The bacterial ortholog MeaB in complex with the
mutase slows that loss (PMID 15523652, PMID 16281286, purified
bacterial proteins). Until now damaged sites appeared only as a
scenario input. Here loaded sites become damaged in proportion to
their own turnover, less so the more MMAA is available to sit on
them. The same MMAA capacity also serves cofactor delivery in
l03_mmut and the GTP-driven off-loading below, so guarding, loading
and repair respond to one stock. Transfer of the bacterial effect to
the human pair is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mmut import capacity, apo
from runs.contributions.l10_propionyl import l_methylmalonyl, mmut
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l12_mocs1 import gtp
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MutaseOffloading(Component):
    source = (
        "Use the shared mature MMAA capacity. Assume one GTP hydrolysis "
        "per transferred cofactor, with a preformed competent MMAB "
        "acceptor site retained in the product. No re-adenosylation or "
        "net ATP chemistry here. Assume half occupancy at 1 U GTP and "
        "0.5 U/T at unit inputs, matching replacement loading. Buffer "
        "water and omit basal futile hydrolysis."
    )
    mmaa: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    receiver: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    half = parameter(1 * U, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    offload = cycle(
        rate=activity * mmaa * damaged * receiver * fuel / (half + fuel),
        per_cycle=[spend(1, damaged), spend(1, receiver), spend(1, fuel),
                   form(1, occupied), form(1, empty), form(1, spent), form(1, pi)],
        publish_extent=True,
    )


class TurnoverInactivation(Component):
    source = (
        "Assumed. One loaded site is lost per hundred turnovers when "
        "unguarded, against the 0.5/(U T) conversion of l10_propionyl. "
        "MMAA occupancy is taken as rapid with a 1 U midpoint and a "
        "bound site is fully guarded. The substrate is not consumed "
        "and the lost adenosyl fragment is not tracked. MMAA is read "
        "and retained."
    )
    holo: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    guard: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    hazard = parameter(0.005 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    inactivate = cycle(rate=hazard * holo * substrate * half / (half + guard),
                       per_cycle=[spend(1, holo), form(1, damaged)], publish_extent=True)


damaged = cell.stock(matrix, "cobii_mmut_sites", U)
receiver = cell.stock(matrix, "available_mmab_acceptor_sites", U)
occupied = cell.stock(matrix, "mmab_bound_cobii", U)
repair = MutaseOffloading(mmaa=capacity, damaged=damaged, receiver=receiver,
                          occupied=occupied, empty=apo, fuel=gtp, spent=gdp, pi=phosphate)
wear = TurnoverInactivation(holo=mmut, substrate=l_methylmalonyl, guard=capacity,
                            damaged=damaged).named("l03_mmut_turnover_inactivation")
parts: tuple[Component, ...] = (repair, wear)
# Move one holo site into damaged and vary GTP at fixed AdoCbl.
# Damaged + apo + holo counts mutase sites. Damaged + occupied counts
# the defective cofactor independently of replacement AdoCbl.
# Lower MMAA at steady propionyl-CoA input and compare damaged sites,
# succinyl-CoA output and GTP spent on off-loading.
start: dict[Stock, Quantity] = {damaged: 0 * U, receiver: 1 * U, occupied: 0 * U}
