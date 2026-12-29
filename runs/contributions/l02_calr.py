"""P27797, PMID 17563366. Luminal CALR competes for the returned
monoglucosylated soluble cohort. Keep cytosolic RNA-binding CALR
separate. Compare CANX available for CDH1 at matched UGGT2 return.
Count one glycan glucose and one CALR per complex until release.
Released clients remain eligible for GANAB or MANEA processing.
Neither encounter guarantees native folding.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_erqc_return import lumen, after
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CalreticulinPass(Component):
    source = (
        "Borrow CANX association and residence for one accessible "
        "Glc1Man9 glycan. Assume calcium replete and helper oxidases "
        "buffered. No inferred preference over CANX."
    )
    free: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * free * client,
                 per_cycle=[move(1, client, held), spend(1, free)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, released), form(1, free)], publish_extent=True)


free = cell.stock(cytosol, "er_luminal_calr", U)
held = cell.stock(cytosol, "er_uggt2_calr_glc1m9", U)
parts: tuple[Component, ...] = (
    CalreticulinPass(free=free, client=lumen, held=held, released=after),
    Access(pool=lumen).named("uggt2_lectin_choice"),
    Access(pool=free).named("calr_luminal_access"),
    synthesis(free, 0.05 * U / T, source="Assume balanced delivery at 1 U free."),
    degradation(free, 0.05 / T, source="Assume free lifetime 20 T like OST-A."),
)
# Hepatocyte total 13.2 million copies and 159-164 h half-lives
# (PMIDs 35579278, 29449567) do not fix free luminal U or T.
start: dict[Stock, Quantity] = {free: 1 * U, held: 0 * U}
