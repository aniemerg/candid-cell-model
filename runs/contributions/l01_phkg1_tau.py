"""Optional PHKG1 holoenzyme contact with soluble 4R tau.

PMID 8999860: rabbit skeletal muscle phosphorylase kinase phosphorylated
tau at multiple sites (2.1 mol phosphate/mol tau overall). Resolve only
Ser262, which strongly lowers lattice binding (PMID 8393323). Use the
MARK1 module's one-mark pool with Ser262 selected for this comparison.
Transfer to the human muscle complex (doi:10.1038/s41467-024-47049-2)
as a substrate compatibility assumption. Neuronal exposure unknown.

At equal soluble tau, compare MAP7D2 decoration with and without active
complex before lattice binding. Count free, bound and marked tau once.
Calcineurin can remove the mark and return one ATP-derived phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l07_mark1 import marked, tau
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PhKTransfer(Component):
    source = (
        "OPM-Q16816-P10636. One active PHKG1 catalytic equivalent per "
        "alpha-beta-gamma-calmodulin unit, four per activated holoenzyme. "
        "Assume preloaded calcium. Borrow MARK1 activity and allocate "
        "two soluble tau uses per T jointly with lattice binding."
    )
    catalytic: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    write = cycle(rate=activity * catalytic * free * atp,
                  per_cycle=[move(1, free, phosphorylated), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "phkg1_active_holoenzyme_sites", U)
parts: tuple[Component, ...] = (
    PhKTransfer(catalytic=active, free=tau, phosphorylated=marked, atp=atp_c, adp=adp_c),
    synthesis(active, 0 * U / T, source="Optional pulse of assembled active sites."),
    degradation(active, 0.1 / T, source="Borrow MARK1 10 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
