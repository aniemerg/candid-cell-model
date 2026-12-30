"""R-HSA-8986181 Q5JRX3. Human mitochondrial peptide clearance, PMC8986780.

Borrow product inhibition from doi:10.1002/1873-3468.14039.
Use the released COX4I1 leader as an illustrative accessible substrate.
Reversible binding represents loss of free MPP capacity affecting both
COX4I1 sorting and PINK1 maturation. Only free leader is degraded.
Sum free, inhibitory and digested equivalents for total leader release.
The model assumes a compatible peptide size, without assigning a site.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l03_mpp_beta import leader as beta_leader
from runs.contributions.l03_timm23_sort import leader, mpp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PresequenceClearance(Component):
    source = (
        "PMID 19196155 reports peptide Km values 1.07 and 0.5 "
        "micromolar at pH 7.5 on other substrates. Use assumed 1 U "
        "midpoint with buffered zinc and water. Choose 1 T occupancy "
        "and digestion timescale at unit enzyme. Limit both competing "
        "free pool withdrawals to 2/T and protect occupied MPP."
    )
    protease: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    peptidase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    beta_bound: Stock = reads_amount(U)
    beta_fragments: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    supply = share(released, capacity=ceiling * released, grant=proportional)
    access = share(peptidase, capacity=ceiling * peptidase, grant=proportional)
    beta_access = share(beta, capacity=ceiling * beta, grant=proportional)
    # Assume equal accessibility and competition per leader, one
    # intact leader per inhibited MPP. Products count parent equivalents.
    inhibit_beta = cycle(rate=binding * beta * peptidase,
                         per_cycle=[spend(1, beta), spend(1, peptidase), form(1, beta_bound)])
    recycle_beta = cycle(rate=release * beta_bound,
                         per_cycle=[spend(1, beta_bound), form(1, beta), form(1, peptidase)])
    inhibit = cycle(rate=binding * released * peptidase,
                    per_cycle=[spend(1, released), spend(1, peptidase), form(1, bound)])
    recycle = cycle(rate=release * bound,
                    per_cycle=[spend(1, bound), form(1, released), form(1, peptidase)])
    _capacity = turnover * protease / (1 * U + released + beta)
    digest_beta = flow(source=beta, target=beta_fragments, rate=_capacity * beta, publish_total=True)
    digest = flow(source=released, target=fragments,
                  rate=_capacity * released, publish_total=True)


active = cell.stock(matrix, "active_pitrm1", U)
bound = cell.stock(matrix, "mpp_with_cox4i1_leader", U)
fragments = cell.stock(matrix, "digested_cox4i1_leader_equivalents", U)
beta_bound = cell.stock(matrix, "mpp_with_atp5f1b_leader", U)
beta_fragments = cell.stock(matrix, "digested_atp5f1b_leader_equivalents", U)
route = PresequenceClearance(protease=active, released=leader, peptidase=mpp,
                             bound=bound, fragments=fragments, beta=beta_leader,
                             beta_bound=beta_bound, beta_fragments=beta_fragments)
# Mathieson PMID 29449567 Data 2 row 3447 nondividing human
# hepatocytes 51.761 and 51.001 h. Assume 10 min/T locally.
# Niu PMID 35579278 EV2 Tab3 row 6145 median 196000 copies/cell
# does not resolve active sites, ploidy or scale to U.
loss = 0.693147 / (51.381 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, loss * (1 * U), source="Assume steady import maintains unit abundance."),
    degradation(active, loss, source="Hepatocyte lifetime proxy above."),
)
start: dict[Stock, Quantity] = {beta_bound: 0 * U, beta_fragments: 0 * U, active: 1 * U, bound: 0 * U, fragments: 0 * U}


# PITRM1 (UniProt Q5JRX3, GO:0004222) supplies the matrix pool read by PresequenceClearance.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PITRM1", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
