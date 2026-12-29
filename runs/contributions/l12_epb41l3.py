"""Q9Y2J2. PMID 12234973 supports direct CADM1-DAL1 association
at cell contacts and dependence on actin integrity. Use the FERM
contact on the same cell's clustered CADM1 tails. Test competition
with FARP1 where these overlap, without assuming a measured exchange
rate or using the separate opposing CADM1 boundary.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_farp1 import tails
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadmAnchor(Component):
    source = (
        "Assume simultaneous contact of one 4.1B with a CADM1 tail "
        "and one accessible ACTB unit. Borrow FARP1 encounter at "
        "1 T with unit partners and 2 T residence. Occupancy protects "
        "the tracked filament unit until the contact releases."
    )
    scaffold: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    attach = cycle(rate=binding * scaffold * tail * polymer,
                   per_cycle=[move(1, tail, held), spend(1, scaffold), spend(1, polymer)],
                   publish_extent=True)
    leave = cycle(rate=off * held,
                  per_cycle=[move(1, held, tail), form(1, scaffold), form(1, polymer)])


free = cell.stock(cytosol, "available_epb41l3", U)
held = cell.stock(cytosol, "clustered_cadm1_epb41l3_actb", U)
parts: tuple[Component, ...] = (
    CadmAnchor(scaffold=free, tail=tails, polymer=filament, held=held),
    Access(pool=tails).named("clustered_cadm1_access"),
)
# Compare RAC1 exchange at matched CADM3 contact input. Count held
# alongside free tails and CADM1:FARP1 and include one ACTB per held.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
