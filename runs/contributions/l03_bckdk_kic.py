"""OmniPath O14874 to P12694. l10_bckdk owns E1 phosphorylation.
PMID 15915669 rat liver BDK association and Genes 13:233 (2022)
discussion of KIC allostery motivate a transient inactive kinase
pool. Use the matrix BCAT2 product separately from cytosolic KIC.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bcat2 import kic
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_bckdk import bckdk
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class KinaseAllostery(Component):
    source = (
        "One KIC per effective kinase site. Assume unit U midpoint "
        "and mean 1 T residence, with immediate reassociation to DBT "
        "after KIC release. Only available kinase is subject to loss."
    )
    free: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * free * ligand,
                 per_cycle=[move(1, free, occupied), spend(1, ligand)], publish_extent=True)
    unbind = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, free), form(1, ligand)], publish_extent=True)


bound = cell.stock(matrix, "kic_bound_bckdk", U)
parts: tuple[Component, ...] = (
    KinaseAllostery(free=bckdk, ligand=kic, occupied=bound),
    Access(pool=bckdk).named("free_bckdk_access"),
    Access(pool=kic).named("matrix_kic_access"),
)
# At matched valine, BCAT2-derived KIC can reduce E1 inhibition but
# also occupy E1 itself. Include bound ligand in the C6 balance.
start: dict[Stock, Quantity] = {bound: 0 * U}
