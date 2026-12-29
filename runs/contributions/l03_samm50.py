"""R-HSA-1268025 (PMIDs 15644312 and 17510655). Represent
SAMM50 and metaxin assistance by one effective insertion capacity,
without assuming a fixed metaxin stoichiometry. Use cytosol for
outer membrane sites and tethered intermediates as in pink1_tom.
The input has reached the IMS side, still requiring insertion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pink1_tom import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BarrelInsertion(Component):
    source = (
        "Assume 1 T for capture at unit SAM, insertion and assembly "
        "at unit partner sets, matching TOM transit. A set contains "
        "all remaining partners per protomer. Ignore oligomer pairing."
    )
    sam: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    barrel: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    pores: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * sam * client,
                    per_cycle=[spend(1, sam), move(1, client, bound)])
    insert = cycle(rate=insertion * bound,
                   per_cycle=[form(1, sam), move(1, bound, barrel)], publish_extent=True)
    finish = cycle(rate=binding * barrel * partners,
                   per_cycle=[move(1, barrel, pores), spend(1, partners)], publish_extent=True)


active, incoming, bound, inserted, rest = (
    cell.stock(cytosol, name, U) for name in (
        "available_samm50_metaxin_sites", "ims_presented_tomm40", "sam_bound_tomm40",
        "inserted_tomm40", "tom_sets_lacking_tomm40",
    )
)
# Mathieson PMID 29449567 Data 2 row 2840. Borrow MTX1 mean
# nondividing hepatocyte half-life for available sites at 10 min/T.
loss = 0.693147 / (121.225 * 6 * T)
parts: tuple[Component, ...] = (
    BarrelInsertion(sam=active, client=incoming, bound=bound, barrel=inserted, partners=rest, pores=free),
    Access(pool=active).named("samm50_access"),
    synthesis(active, loss * (1 * U), source="Balance one assumed U of free sites."),
    degradation(active, loss, source="MTX1 proxy. Bound sites protected."),
)
# Only completed barrels add to the PINK1 free + occupied site sum.
start: dict[Stock, Quantity] = {active: 1 * U, incoming: 0 * U, bound: 0 * U, inserted: 0 * U, rest: 0 * U}
