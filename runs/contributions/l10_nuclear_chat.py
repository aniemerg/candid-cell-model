"""Supply an optional nuclear 82 kDa ChAT cohort and choline pulse.
At fixed initial acetyl-CoA compare SAGA demand met with and without
this cohort. In the opposite direction acetylcholine and free CoA
can refill donor. Count choline plus ester, and free plus acylated CoA.
No implied exchange with cytosolic ChAT or presynaptic vesicles.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_saga import acetyl_coa, coa
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class NuclearCholineTransfer(Component):
    source = (
        "Human 82 kDa isoform nuclear targeting PMID 10383456. "
        "P28329 RHEA:18824, Human-GEM MAR08362. Nuclear transfer is "
        "conditional, localization alone does not measure flux. Assume "
        "dilute 1/T at unit inputs and tenfold forward bias for acetyl "
        "thioester transfer. No fitted nuclear equilibrium constant."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    forward = parameter(1 / (U * U * T), nonnegative=True)
    backward = parameter(0.1 / (U * U * T), nonnegative=True)
    acetylate = cycle(
        rate=forward * enzyme * donor * alcohol,
        per_cycle=[move(1, donor, free), move(1, alcohol, ester)], publish_extent=True,
    )
    recover = cycle(
        rate=backward * enzyme * free * ester,
        per_cycle=[move(1, free, donor), move(1, ester, alcohol)], publish_extent=True,
    )


active = cell.stock(nucleus, "active_chat_82kda", U)
choline = cell.stock(nucleus, "choline", U)
ach = cell.stock(nucleus, "acetylcholine", U)
route = NuclearCholineTransfer(enzyme=active, donor=acetyl_coa, free=coa, alcohol=choline, ester=ach)
parts: tuple[Component, ...] = (
    route, Access(pool=coa).named("nuclear_coa_access"),
    degradation(active, 0.05 / T, source="Finite imported pulse only. Assume 20 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, choline: 0 * U, ach: 0 * U}
