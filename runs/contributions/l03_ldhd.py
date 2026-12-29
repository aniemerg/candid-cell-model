"""MAR03859, Q86WU2. PMID 38413804 Fig 3 shows human LDHD dependence
of D-lactate respiration and direct cytochrome c reduction by purified
enzyme. Assume the active inner-membrane cohort faces cytochrome c
in the IMS. Collapse fast outer membrane passage of small acids into
cytosolic pools. Pyruvate needs MPC for matrix entry. Keep the shared
respiratory cyt c ledger and IMS naming used by SUOX.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_hagh import acid
from runs.contributions.l10_pyruvate import pyruvate
from runs.contributions.l10_respiration import oxidized_c, reduced_c
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DLactateRespiration(Component):
    source = (
        "Retain FAD and divalent metal on active enzyme. Buffer two "
        "protons. Collapse successive one-electron donations into one "
        "demand, first order in ferric cyt c as in complex III. Assume "
        "one turnover/T at unit partners. No gradient generation here."
    )
    active: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    oxidation = cycle(rate=k * active * hydroxy * ferric,
                      per_cycle=[move(1, hydroxy, keto), move(2, ferric, ferrous)], publish_extent=True)


active = cell.stock(matrix, "ims_active_ldhd", U)
route = DLactateRespiration(active=active, hydroxy=acid, keto=pyruvate, ferric=oxidized_c, ferrous=reduced_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Illustrative balanced delivery of loaded LDHD."),
    degradation(active, 0.05 / T, source="Borrow HAGH 20 T lifetime for this pulse."),
)
# Compare k=0 to reference at equal HAGH input. Each D-lactate removed
# returns one C3 and two reduced cytochromes for complex IV without QH2.
start: dict[Stock, Quantity] = {active: 1 * U}
