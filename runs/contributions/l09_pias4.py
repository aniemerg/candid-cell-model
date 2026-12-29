"""VHL partition between SUMO modification and Elongin binding.

R-HSA-4551721 and PMID 20300531 support PIAS4-dependent VHL K171
modification and oligomerization. Borrow reduced Elongin C binding
from the 786-O cell study as an exclusion limit for the modified pool.
Test this limit with an optional free VHL cohort. Compare Elongin ABC
assembly at matched VHL with and without available SUMO1 donor. Include
VHL-bound B/C in l04_elob totals. No inference about oxygen response.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l04_elob import ElonginExchange, pair
from runs.contributions.l09_arf import charged, free
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class VhlSumoylation(Component):
    source = (
        "Assume one SUMO1 transfer from charged UBC9 to each free VHL, "
        "at the l04_elob 1/T docking hazard for unit enzyme and donor. "
        "Retain modified monomer equivalents without resolving oligomer "
        "size or deconjugation. Nuclear B/C access follows l04_elob."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * ligase * donor * client,
        per_cycle=[move(1, donor, discharged), move(1, client, modified)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_pias4", U)
vhl = cell.stock(nucleus, "free_vhl", U)
marked = cell.stock(nucleus, "sumo1_vhl", U)
bound = cell.stock(nucleus, "vhl_elob_eloc", U)
transfer = VhlSumoylation(ligase=active, donor=charged, discharged=free, client=vhl, modified=marked)
exchange = ElonginExchange(pair=pair, partner=vhl, complexed=bound).named("vhl_exchange")
parts: tuple[Component, ...] = (
    transfer, exchange, Access(pool=vhl).named("free_vhl_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced nuclear supply at 1 U."),
    degradation(active, 0.1 / T, source="Assume ten docking times for PIAS4 lifetime."),
)
# VHL is a closed noncatalytic client cohort. No CUL2 recruitment here.
start: dict[Stock, Quantity] = {active: 1 * U, vhl: 0 * U, marked: 0 * U, bound: 0 * U}
