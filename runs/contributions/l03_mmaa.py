"""Q8IVH4, PMC10356863 and Allosteric Regulation of Oligomerization
by a B12 Trafficking G-Protein (2019). Distinguish GTP hydrolysis
during cob(II)alamin off-loading from l03_mmut delivery of already
adenosylated cofactor. The 42 and 330 micromolar GTP Km entries
(PMIDs 28497574 and 20876572) concern GTPase assays. MMUT stimulates
hydrolysis. Neither measures the complete repair reaction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mmut import capacity, apo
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


damaged = cell.stock(matrix, "cobii_mmut_sites", U)
receiver = cell.stock(matrix, "available_mmab_acceptor_sites", U)
occupied = cell.stock(matrix, "mmab_bound_cobii", U)
repair = MutaseOffloading(mmaa=capacity, damaged=damaged, receiver=receiver,
                          occupied=occupied, empty=apo, fuel=gtp, spent=gdp, pi=phosphate)
parts: tuple[Component, ...] = (repair,)
# Move one holo site into damaged and vary GTP at fixed AdoCbl.
# Damaged + apo + holo counts mutase sites. Damaged + occupied counts
# the defective cofactor independently of replacement AdoCbl.
start: dict[Stock, Quantity] = {damaged: 0 * U, receiver: 1 * U, occupied: 0 * U}
