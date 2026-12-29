"""Human-GEM 2.2.0 MAR03034 (CC BY 4.0), Q9UKG9.
Forward transfer from resolved C8 and conditional C10-derived
shortened ester already supplies one octanoylcarnitine pool.
Return all reverse C8 to the resolved cohort without duplicating
the reverse reaction. Compare C6 delivery to NUDT7 across local
CoA at fixed ester. Every recovery frees one carnitine and
retains one CoA in the product.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l10_crot as ref
from runs.contributions.l06_px_c12_to_c8 import c8


class EsterRecovery(Component):
    source = (
        "MAR03034 PMID 1735445. Assume unit equilibrium ratio as "
        "for l08_crot_c6, shared dilute CROT. Retain current lifetime "
        "since hepatic hours have no common T mapping."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    carnitine: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    reverse_ratio = parameter(1, nonnegative=True)
    recover = cycle(rate=reverse_ratio * ref.route.activity * enzyme * ester * free,
                    per_cycle=[move(1, ester, carnitine), move(1, free, donor)], publish_extent=True)


parts: tuple[Component, ...] = (
    EsterRecovery(enzyme=ref.active, ester=ref.ester, free=ref.coa, carnitine=ref.carnitine, donor=c8),
)
start: dict[Stock, Quantity] = {}
