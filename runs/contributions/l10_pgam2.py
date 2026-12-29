"""In an optional muscle pulse compare ENO1 and PHGDH access
with PGAM1 supply suppressed and PGAM2 sites preloaded. Accumulating
PEP can limit redistribution. Retain one phosphate and a three-carbon
skeleton in either direction. Hold mutase priming state fixed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_gapdh import pg3
from runs.contributions.l10_phgdh import pg2
from runs.contributions.l10_pyruvate import pep
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuscleMutase(Component):
    source = (
        "P15259 RHEA:15901. Mouse muscle and kidney isozyme kinetics "
        "PMID 2994951 motivate PEP inhibition. Assume common substrate "
        "and inhibitor midpoint 1 U and a 5:1 dilute preference for "
        "return to 3-PG. This is an illustrative equilibrium bias "
        "before allocation, not a human measurement. Assume active "
        "phosphohistidine sites and buffered bisphosphoglycerate."
    )
    sites: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    bias = parameter(5, nonnegative=True)
    _rate = turnover * sites / (1 * U + three + two + inhibitor)
    forward = flow(source=three, target=two, rate=_rate * three, publish_total=True)
    backward = flow(source=two, target=three, rate=bias * _rate * two, publish_total=True)


active = cell.stock(cytosol, "active_pgam2_sites", U)
route = MuscleMutase(sites=active, three=pg3, two=pg2, inhibitor=pep)
parts: tuple[Component, ...] = (
    route, Access(pool=pg2).named("pgam2_eno1_access"),
    synthesis(active, 0 * U / T, source="Optional pulse of competent muscle dimer sites."),
    degradation(active, 0.05 / T, source="Borrow illustrative CKM lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
