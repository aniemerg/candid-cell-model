"""Q53S58 PMID 29154948, human HEK293. TMEM177 associates
with COX2 and SCO2 in a COX20-dependent manner. Sample the
oriented COX20:COX2 cohort. Hypothesize that occupancy delays
unassisted access while allowing SCO2-mediated reduction.
No direct copper transfer by TMEM177 or obligatory role inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_sco2 import active, reducing, spent, ready
from runs.contributions.l03_timm23_sort import exposed
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TmemHandoff(Component):
    source = (
        "Assume one factor per COX20 complex. Choose unit binding "
        "and two T mean residence before spontaneous release. "
        "Use the l02_sco2 dilute reduction slope and one pair "
        "of reducing equivalents. Retain COX20 for COX16 docking."
    )
    factor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * factor * client,
                 per_cycle=[move(1, client, bound), spend(1, factor)])
    leave = cycle(rate=release * bound,
                  per_cycle=[move(1, bound, client), form(1, factor)])
    transfer = cycle(rate=reduction * bound * enzyme * donor,
                     per_cycle=[move(1, bound, product), form(1, factor), move(1, donor, spent)],
                     publish_extent=True)


factor = cell.stock(matrix, "available_tmem177", U)
bound = cell.stock(matrix, "tmem177_cox20_mt_co2", U)
parts: tuple[Component, ...] = (
    TmemHandoff(factor=factor, client=exposed, bound=bound, enzyme=active,
                donor=reducing, spent=spent, product=ready),
    Access(pool=factor).named("tmem177_free_access"),
    Access(pool=bound).named("tmem177_client_access"),
    synthesis(factor, 0.05 * U / T, source="Assume unit free capacity at balance."),
    degradation(factor, 0.05 / T, source="Borrow COX20 free lifetime."),
)
# Compare COX16 recruitment under limiting reducing equivalents
# as TMEM177 varies. Bound retains one COX20 and one CO2 each.
start: dict[Stock, Quantity] = {factor: 1 * U, bound: 0 * U}
