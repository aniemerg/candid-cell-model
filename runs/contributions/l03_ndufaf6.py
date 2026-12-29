"""Q330K2 isoform 1, PMID 22019594, doi:10.1038/s42255-024-01039-2.
Human NDUFAF6 facilitates incorporation of NDUFS8. Retain the basal
route in l03_ndufs8 given residual assembly without the factor.
Use the matrix face of the inner membrane and assume loading precedes
recruitment. Do not infer an additional direct action on ND1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_ndufs8 import holo, rest, module
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class QRecruitment(Component):
    source = (
        "Assume one transient contact per loaded NDUFS8, with capture "
        "and transfer matching basal Q assembly at unit stocks. "
        "Allow spontaneous return after 2 T on average. Retain the "
        "factor across delivery over a short closed assembly pulse."
    )
    factor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=encounter * loaded * factor,
                    per_cycle=[move(1, loaded, held), spend(1, factor)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, loaded), form(1, factor)])
    transfer = cycle(rate=encounter * held * partners,
                     per_cycle=[move(1, held, complete), spend(1, partners), form(1, factor)],
                     publish_extent=True)


factor = cell.stock(matrix, "available_ndufaf6", U)
held = cell.stock(matrix, "ndufaf6_loaded_ndufs8", U)
parts: tuple[Component, ...] = (
    QRecruitment(factor=factor, loaded=holo, held=held, partners=rest, complete=module),
    Access(pool=holo).named("ndufs8_recruitment_access"),
    Access(pool=rest).named("q_module_recruitment_access"),
    Access(pool=held).named("ndufaf6_handoff_access"),
)
# Vary free factor and compare early Q output with scarce or ample
# NDUFS2:3:7. Each held unit reserves two [4Fe-4S] clusters and
# one factor, which becomes available on either exit.
start: dict[Stock, Quantity] = {factor: 1 * U, held: 0 * U}
