"""An optional soluble pulse with exposed FEM1A-compatible C termini.

R03 CPX-2217 Description and Complex properties (ECO:0005547). Each
active unit counts assembled CRL2–FEM1A with Elongin B/C. The (0)
multiplicities remain unresolved. PMID 33398168 structure, binding and
protein stability evidence distinguishes FEM1A/C recognition from FEM1B.
Keep that selectivity in the supplied cohort, separate recognition from
tagging, and make no endogenous protein or chain-length assignment.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Recognition(Component):
    source = (
        "CPX-2217 GO:0140627. Assume reversible docking, one client per "
        "assembled ligase unit and one precharged ubiquitin package per "
        "commitment. Choose 1 T mean encounter at unit ligase abundance, "
        "and twofold faster commitment than escape at unit donor abundance "
        "to permit both fates. Occupied ligase is protected until release."
    )
    free: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(
        rate=binding * free * client,
        per_cycle=[spend(1, free), spend(1, client), form(1, complexed)],
    )
    release = cycle(
        rate=escape * complexed,
        per_cycle=[spend(1, complexed), form(1, client), form(1, free)],
    )
    tag = cycle(
        rate=transfer * complexed * donor,
        per_cycle=[spend(1, complexed), spend(1, donor), form(1, free), form(1, tagged)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_crl2_fem1a", U)
client = cell.stock(cytosol, "fem1a_exposed_clients", U)
bound = cell.stock(cytosol, "fem1a_bound_clients", U)
donor = cell.stock(cytosol, "charged_ubiquitin_packages", U)
tagged = cell.stock(cytosol, "fem1a_tagged_clients", U)
occupied = cell.stock(cytosol, "proteasome_fem1a_clients", U)
products = cell.stock(cytosol, "fem1a_client_peptide_equivalents", U)
supply = synthesis(active, 0.05 * U / T, source="Assume steady assembly for 0.5 U idle ligase.")
loss = degradation(active, 0.1 / T, source="Assume free lifetime 10 T as for nuclear SCF.")
recognition = Recognition(free=active, client=client, complexed=bound, donor=donor, tagged=tagged)
delivery = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_fem1a")
processing = p.Process(bound=occupied, free=p.free, products=products).named("process_fem1a")
parts: tuple[Component, ...] = (
    supply, loss, recognition, delivery, processing,
    p.Access(pool=active).named("free_fem1a_access"),
    p.Access(pool=bound).named("bound_fem1a_access"),
)
# Initial donor supply suffices for one synthetic 1 U pulse. No pulse by default.
start: dict[Stock, Quantity] = {
    active: 0.5 * U, donor: 1 * U, client: 0 * U, bound: 0 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
