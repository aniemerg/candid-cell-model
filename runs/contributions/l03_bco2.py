"""Q9BYV7 RHEA:26389 PMID 11278918. Select human tissue with
competent mitochondrial BCO2 (expression context PMID 15983114).
Follow only the first eccentric cleavage of all-trans beta-carotene.
Use matrix indexing for the mitochondrial membrane substrate.

R-HSA-5164399 writes the catalyst as BCO2 with Fe2+, and this file did
not mention the metal at all. Like BCO1 in l10_bco1, BCO2 is a non-heme
iron carotenoid oxygenase, so sites are counted here in two states: apo
sites arrive without the metal and take one Fe(II) to become competent,
reversibly. The difference from BCO1 is which iron: this enzyme is in
the matrix, so it draws the matrix Fe(II) of l01_niaufx, the pool
frataxin loads in l03_fxn and the iron-sulfur assembly and ETHE1 draw,
not the cytosolic labile iron that BCO1 uses. The two carotenoid
oxygenases therefore compete for carotene but for different iron pools,
and only the mitochondrial one is affected by matrix iron handling.

How it changes the eligible substrate. Nothing downstream of the
eccentric cleavage can start without a loaded site, so the beta-ionone
and the 10-prime-apo-carotenal that this step supplies now depend on
matrix iron as well as on the partitioned carotene and oxygen. With
iron absent the partition still fills the membrane pool, so carotene
accumulates at the enzyme and the central cleavage of l10_bco1 keeps
the bulk pool instead, which is the competition this adds.

Measured, borrowed, assumed. Measured: the eccentric cleavage and its
products, already cited, and the iron requirement of this enzyme class.
Borrowed: the loading form and both rates, from the magnesium
metalation of l03_nt5m through the BCO1 version in l10_bco1. Assumed:
one iron per site, and no affinity of BCO2 for matrix Fe(II). Apo sites
keep the conditional zero supply the loaded cohort had.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import iron
from runs.contributions.l03_tmlhe import oxygen
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_bco1 import IronMetalation, carotene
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


class MatrixIronMetalation(IronMetalation):
    source = (
        "R-HSA-5164399 writes the catalyst as BCO2 with Fe2+. One "
        "non-heme iron per site from the matrix Fe(II) of l01_niaufx, "
        "returned on release, on the loading rates l10_bco1 borrows for "
        "the cytosolic enzyme. No Fe(II) affinity for human BCO2 is used."
    )


apo, active, local, ionone, aldehyde = (
    cell.stock(matrix, name, U) for name in (
        "apo_bco2", "active_bco2", "membrane_beta_carotene", "beta_ionone",
        "10_prime_apo_beta_carotenal",
    )
)
route = EccentricCleavage(enzyme=active, bulk=carotene, local=local, oxygen=oxygen,
                          short=ionone, long=aldehyde)
parts: tuple[Component, ...] = (
    route, Access(pool=carotene).named("carotene_partition"),
    Access(pool=local).named("mitochondrial_carotene_access"),
    MatrixIronMetalation(apo=apo, metal=iron, holo=active).named("l03_bco2_iron_loading"),
    # Loading and loss draw the apo sites; release and loss draw the
    # loaded ones. Each gets one policy here, where both are declared.
    Access(pool=apo).named("apo_bco2_access"),
    Access(pool=active).named("loaded_bco2_access"),
    synthesis(apo, 0 * U / T, source="Optional BCO2 pulse alongside BCO1."),
    degradation(apo, 0.1 / T, source="Assume 10 T lifetime."),
    degradation(active, 0.1 / T, source="Same lifetime; iron is not assumed to stabilise."),
)
# At equal C40 input compare BCO1 retinal formation. Central cleavage
# gives two C20 molecules, eccentric cleavage one C13 and one C27.
start: dict[Stock, Quantity] = {x: 0 * U for x in (apo, active, local, ionone, aldehyde)}
