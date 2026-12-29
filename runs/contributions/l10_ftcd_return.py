"""MAR04658. At matched AMDHD1 flux compare FTCD cyclization and
THF available to SHMT1 as glutamate increases. Reuse the private
intermediate within the existing FTCD site population. Return one
folate and one glutamyl skeleton with a single formimino carbon.
No ammonium is released until cyclization.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_ftcd import active, figlu, glutamate, intermediate, thf
from runs.contributions.l09_turnover import Access


class FormiminoReturn(Component):
    source = (
        "O95954 RHEA:15097. BRENDA EC 2.1.2.5 describes equilibrium "
        "favoring formimino-THF plus glutamate. Assume hundredfold "
        "forward bias against the l01_ftcd 1/(U² T) dilute coefficient "
        "with buffered protons. No direct human equilibrium assumed."
    )
    sites: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    reverse = parameter(0.01 / (U * U * T), nonnegative=True)
    restore = cycle(rate=reverse * sites * loaded * amino,
                    per_cycle=[move(1, loaded, free), move(1, amino, recovered)], publish_extent=True)


parts: tuple[Component, ...] = (
    FormiminoReturn(sites=active, loaded=intermediate, amino=glutamate, free=thf, recovered=figlu),
    Access(pool=intermediate).named("ftcd_formimino_access"),
)
start: dict[Stock, Quantity] = {}
