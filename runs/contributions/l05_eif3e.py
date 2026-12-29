"""P60228. Mammalian eIF4G1 binding via eIF3e (PMC1880881)
supports resolving this interface during capped mRNA recruitment.
Assume one e subunit completes a preformed scaffold, with the other
subunits present as a set. Count a closed cytosolic cohort over
the scan. No conversion of hepatocyte protein half-lives.

Assume assembly on the MAP1B cap binding scale of 2/(U T), 2 T
free complex residence and 3/T access. CDC25C uses one assembled
unit until start commitment. Other templates retain implicit eIF3."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move, share, proportional


class EIF3Recruitment(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(assembled, capacity=ceiling * assembled, grant=proportional)
    bind = cycle(rate=capture * free * scaffold,
                 per_cycle=[move(1, scaffold, assembled), spend(1, free)])
    split = cycle(rate=release * assembled,
                  per_cycle=[move(1, assembled, scaffold), form(1, free)])


free = cell.stock(cytosol, "available_eif3e", U)
scaffold = cell.stock(cytosol, "eif3_without_e", U)
assembled = cell.stock(cytosol, "recruitable_eif3", U)
reaction = EIF3Recruitment(
    free=free,
    scaffold=scaffold,
    assembled=assembled,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    free: 1 * U,
    scaffold: 1 * U,
    assembled: 0 * U,
}
