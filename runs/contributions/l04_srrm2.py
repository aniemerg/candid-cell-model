"""Q9UQ35. Human extract studies (PMID 9531537) support SRm160
and SRm300 in a coactivator complex. Allow supplied free SRRM2
to recruit an available SRRM1 equivalent. Treat the two as 1:1
effective partners, with other SR proteins buffered. Assume stable
association throughout the short coactivation window. No universal
requirement for SRRM2 or kinetic conversion of hepatocyte half-lives.

Compare equal free SRRM1 and pending input with and without free
SRRM2 for delivery to DHX16. Each new set carries one of each
subunit in free or bound states. Preassembled sets remain intact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l04_srrm1 import free
from runs.nuclear_inventory import cell, nucleus


class SrmAssociation(Component):
    source = "Borrow the 0.5 T unit-partner encounter delay from Coactivation."
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    join = cycle(rate=association * small * large,
                 per_cycle=[move(1, small, assembled), spend(1, large)], publish_extent=True)


small = cell.stock(nucleus, "unpaired_srrm1", U)
large = cell.stock(nucleus, "unpaired_srrm2", U)
parts: tuple[Component, ...] = (SrmAssociation(small=small, large=large, assembled=free),)
start: dict[Stock, Quantity] = {small: 0 * U, large: 0 * U}
