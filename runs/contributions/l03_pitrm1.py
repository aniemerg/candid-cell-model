"""Q5JRX3. Human mitochondrial peptide clearance, PMC8986780.

Borrow product inhibition from doi:10.1002/1873-3468.14039.
Use the released COX4I1 leader as an illustrative accessible substrate.
Reversible binding represents loss of free MPP capacity affecting both
COX4I1 sorting and PINK1 maturation. Only free leader is degraded.
Sum free, inhibitory and digested equivalents for total leader release.
The model assumes a compatible peptide size, without assigning a site.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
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
    fragments: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    supply = share(released, capacity=ceiling * released, grant=proportional)
    access = share(peptidase, capacity=ceiling * peptidase, grant=proportional)
    inhibit = cycle(rate=binding * released * peptidase,
                    per_cycle=[spend(1, released), spend(1, peptidase), form(1, bound)])
    recycle = cycle(rate=release * bound,
                    per_cycle=[spend(1, bound), form(1, released), form(1, peptidase)])
    digest = flow(source=released, target=fragments,
                  rate=turnover * protease * released / (1 * U + released), publish_total=True)


active = cell.stock(matrix, "active_pitrm1", U)
bound = cell.stock(matrix, "mpp_with_cox4i1_leader", U)
fragments = cell.stock(matrix, "digested_cox4i1_leader_equivalents", U)
route = PresequenceClearance(protease=active, released=leader, peptidase=mpp,
                             bound=bound, fragments=fragments)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume steady import maintains unit abundance."),
    degradation(active, 0.05 / T, source="Borrow MPP 20 T lifetime without converting hepatocyte hours."),
)
start: dict[Stock, Quantity] = {active: 1 * U, bound: 0 * U, fragments: 0 * U}
