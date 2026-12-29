"""Q9BYV7 RHEA:26389 PMID 11278918. Select human tissue with
competent mitochondrial BCO2 (expression context PMID 15983114).
Follow only the first eccentric cleavage of all-trans beta-carotene.
Use matrix indexing for the mitochondrial membrane substrate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l03_tmlhe import oxygen
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_bco1 import carotene
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EccentricCleavage(Component):
    source = (
        "Assume reversible lipid partition with equal accessible "
        "capacities and 2 T residence. Borrow BCO1 turnover 0.5/T "
        "and 1 U oxygen midpoint. Use an assumed 1 U carotene midpoint "
        "without extrapolating recombinant BCO1 affinity."
    )
    enzyme: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    exchange = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=bulk, target=local, rate=exchange * bulk)
    return_lipid = flow(source=local, target=bulk, rate=exchange * local)
    cleave = cycle(
        rate=turnover * enzyme * local / (1 * U + local) * oxygen / (1 * U + oxygen),
        per_cycle=[spend(1, local), spend(1, oxygen), form(1, short), form(1, long)],
        publish_extent=True,
    )


active, local, ionone, aldehyde = (
    cell.stock(matrix, name, U) for name in (
        "active_bco2", "membrane_beta_carotene", "beta_ionone", "10_prime_apo_beta_carotenal",
    )
)
route = EccentricCleavage(enzyme=active, bulk=carotene, local=local, oxygen=oxygen,
                          short=ionone, long=aldehyde)
parts: tuple[Component, ...] = (
    route, Access(pool=carotene).named("carotene_partition"),
    Access(pool=local).named("mitochondrial_carotene_access"),
    synthesis(active, 0 * U / T, source="Optional BCO2 pulse alongside BCO1."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime."),
)
# At equal C40 input compare BCO1 retinal formation. Central cleavage
# gives two C20 molecules, eccentric cleavage one C13 and one C27.
start: dict[Stock, Quantity] = {x: 0 * U for x in (active, local, ionone, aldehyde)}
