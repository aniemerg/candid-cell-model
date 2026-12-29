"""Q8WVK7, PMIDs 17093495 and 19289083. Replace the supplied
SKA1:2 pair with individual subunits and compare engaged NDC80
occupancy at fixed SKA3. Each pair and trimer retains one of each,
each hexamer or occupied KMN two of each (PMID 28479321).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska3 import partners
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SkaPairing(Component):
    source = (
        "Model a reversible SKA1:2 precursor before SKA3 incorporation. "
        "Order is assumed. Match the 1 T unit-input encounter and 2 T "
        "residence of the KMN docking pulse. Omit free chain turnover."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=binding * first * second,
                 per_cycle=[move(1, first, pair), spend(1, second)], publish_extent=True)
    leave = cycle(rate=off * pair, per_cycle=[move(1, pair, first), form(1, second)])


first = cell.stock(cytosol, "free_ska1", U)
second = cell.stock(cytosol, "free_ska2", U)
parts: tuple[Component, ...] = (
    SkaPairing(first=first, second=second, pair=partners),
    Access(pool=partners).named("ska_pair_access"),
    # Free SKA2 gained a second consumer: l01b_ska_subunit_stability
    # presents the unpaired chain to the proteasome (PMID 17093495, SKA1
    # required for SKA2 stability). The ceiling is declared once here in
    # the owner's file so pairing and presentation share the pool.
    Access(pool=second).named("free_ska2_access"),
)
start: dict[Stock, Quantity] = {first: 0 * U, second: 0 * U}
