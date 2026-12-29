"""Human-GEM MAR06414. Resolve only the reverse transfer
in P36957. l10_dlst already releases succinyl-CoA. The arm
is a catalytic state on the same matrix complex, never free
lipoamide. Neither OGDH decarboxylation nor DLD is reversed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dlst import reduced, acylated, succinyl, coa


class SuccinylReturn(Component):
    source = (
        "Assume a tenth of the l10_dlst dilute forward coefficient "
        "to represent forward bias. No measured equilibrium inferred. "
        "Only accessible dithiol arms can accept the C4 group."
    )
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    arm: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    transfer = parameter(0.1 / (U * T), nonnegative=True)
    recover = cycle(rate=transfer * arm * donor,
                    per_cycle=[move(1, donor, free), move(1, arm, occupied)], publish_extent=True)


# One returned C4 competes with SUCLA2 and removes one dithiol
# from DLD access. Total E1 events equal net C4 release plus the
# gain in occupied arms. Reductive return of NADH is excluded.
parts: tuple[Component, ...] = (
    SuccinylReturn(donor=succinyl, free=coa, arm=reduced, occupied=acylated),
    Access(pool=reduced).named("ogdh_dithiol_access"),
)
start: dict[Stock, Quantity] = {}
