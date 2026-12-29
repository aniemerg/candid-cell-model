"""O75489 NDUFS3. PMC3412381 human fibroblasts support early
Q-module assembly and ND1 stabilization by NDUFAF3 and NDUFAF4.
Treat assistance as transient on the matrix face. Assign catalytic
RHEA:29091 only to downstream complete complex I.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_ndufs8 import pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Pairing(Component):
    source = (
        "Assume one free competent NDUFAF3/4 set captures one "
        "NDUFS2 and one NDUFS3. Return both factors together "
        "before N2 addition by hypothesis. Borrow one T per stage "
        "at unit subunits from the Q-module assembly model."
    )
    factors: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = cycle(
        rate=capture * factors * two * three,
        per_cycle=[spend(1, factors), spend(1, two), spend(1, three), form(1, held)],
    )
    finish = cycle(
        rate=release * held,
        per_cycle=[spend(1, held), form(1, factors), form(1, product)], publish_extent=True,
    )


factors, two, three, held = (
    cell.stock(matrix, name, U) for name in (
        "ndufaf3_4_sets", "free_ndufs2", "free_ndufs3", "ndufaf3_4_on_ndufs2_3",
    )
)
route = Pairing(factors=factors, two=two, three=three, held=held, product=pair).named("ndufs3_pairing")
# Closed subunit pulse. PMID 29449567 row 2967 hepatocyte half-lives
# 135.021 and 134.495 h do not resolve unassembled NDUFS3.
parts: tuple[Component, ...] = (
    route, Access(pool=factors).named("ndufaf3_4_access"),
    synthesis(factors, 0.05 * U / T, source="Balance unit factor set."),
    degradation(factors, 0.05 / T, source="Borrow NDUFAF7 lifetime for free sets."),
)
# Vary NDUFS3 at matched NDUFS2 and loaded NDUFS7. Each pair
# withholds one of each subunit. Held pairs also sequester factors.
start: dict[Stock, Quantity] = {factors: 1 * U, two: 0 * U, three: 0 * U, held: 0 * U}
