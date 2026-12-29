"""Reactome R-HSA-9033509 and PMID 22371489. USP9X acts on the
PEX5 thioester in human cell extracts. Resolve occupancy for both
clients. Recovery of PEX5L supports PTS2 capture, while untyped
PEX5 recycles to ACOT4 import. UBA6 receives the common product.

Each bound stock counts once in enzyme, receptor and ubiquitin
balances. Only free enzyme undergoes turnover in l08_pex5.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_pex5 import conjugate, pex5, usp9x
from runs.contributions.l08_pex7 import long_conjugate
from runs.contributions.l08_pts2 import pex5l
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReleaseReceptor(Component):
    source = (
        "Split the prior assumed 1 T unit-input recovery equally between "
        "productive capture and cleavage. Equal access for both cohorts, "
        "water buffered and no spontaneous hydrolysis in this comparison."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    cleavage = parameter(2 / T, nonnegative=True)
    bind = cycle(rate=association * client * enzyme,
                 per_cycle=[move(1, client, bound), spend(1, enzyme)], publish_extent=True)
    release = cycle(rate=cleavage * bound,
                    per_cycle=[move(1, bound, receptor), form(1, enzyme), form(1, ub)],
                    publish_extent=True)


first = cell.stock(cytosol, "usp9x_ub_pex5", U)
second = cell.stock(cytosol, "usp9x_ub_pex5l", U)
parts: tuple[Component, ...] = (
    Access(pool=usp9x).named("usp9x_access"),
    ReleaseReceptor(enzyme=usp9x, client=conjugate, bound=first, receptor=pex5,
                    ub=ubiquitin).named("release_pts1_receptor"),
    ReleaseReceptor(enzyme=usp9x, client=long_conjugate, bound=second, receptor=pex5l,
                    ub=ubiquitin).named("release_pts2_receptor"),
)
start: dict[Stock, Quantity] = {first: 0 * U, second: 0 * U}
