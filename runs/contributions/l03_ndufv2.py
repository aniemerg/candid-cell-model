"""P19404 NDUFV2, one N1a [2Fe-2S] cluster per subunit.
PMC3839705 places cofactor-bearing V2 in the matrix peripheral
arm. Count one copy per NDUFV1 partner set. No independent
NADH oxidation or direct quinone reduction by this subunit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import small
from runs.contributions.l03_ndufv1 import ComplementarySet, partners
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class N1aInsertion(Component):
    source = (
        "Follow a pulse of imported apo V2. Assume nonlimiting "
        "transfer machinery and 1 T mean loading at unit donor. "
        "Use existing MOCS1 cluster allocation, then track loaded "
        "V2 entering sets still awaiting NDUFV1."
    )
    apo: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    insert = cycle(
        rate=activity * apo * cluster,
        per_cycle=[spend(1, apo), spend(1, cluster), form(1, holo)], publish_extent=True,
    )


class V2Allocation(ComplementarySet):
    source = "Borrow NDUFV1 unit assembly rate for matched V2 and remaining partner sets."


apo = cell.stock(matrix, "apo_ndufv2", U)
holo = cell.stock(matrix, "n1a_loaded_ndufv2", U)
rest = cell.stock(matrix, "complementary_sets_before_ndufv1_v2", U)
insert = N1aInsertion(apo=apo, cluster=small, holo=holo)
assemble = V2Allocation(loaded=holo, partners=rest, complete=partners)
# Closed pulse as for V1. PMID 29449567 hepatocyte half-lives
# 92.711 and 84.34 h (Data 2 row 2974) do not isolate apo turnover.
# With MOCS1 maturation enabled vary apo V2 at fixed cluster supply.
# Each loaded or incorporated V2 retains two Fe and two S.
# New sets here and N-module replacement in l03_n_module_salvage both
# draw on loaded V2.
parts: tuple[Component, ...] = (
    insert, assemble, Access(pool=holo).named("loaded_ndufv2_access"),
)
start: dict[Stock, Quantity] = {apo: 0 * U, holo: 0 * U, rest: 0 * U}
