"""Human-GEM MAR04597, Q8N5Z0. Follow the C6 skeleton from
ALDH7A1 to DHTKD1. The reverse uses glutamate and competes with
DHTKD1 and SLC25A21 for matrix oxoadipate. Reuse PLP-loaded AADAT.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_aadat import active, alpha_ketoglutarate, glutamate
from runs.contributions.l03_dhtkd1 import substrate
from runs.contributions.l11_aldh7a1 import aminoacid


class AdipateTransfer(Component):
    source = (
        "Borrow AADAT dilute kynurenine coefficient for both directions. "
        "Assume unit equilibrium ratio in absence of matrix thermodynamics."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    kg: Stock = reads_amount(U)
    forward = parameter(0.5 / (U * U * T), nonnegative=True)
    reverse = parameter(0.5 / (U * U * T), nonnegative=True)
    aminate = cycle(rate=forward * enzyme * keto * glu,
                    per_cycle=[move(1, keto, amino), move(1, glu, kg)], publish_extent=True)
    donate = cycle(rate=reverse * enzyme * amino * kg,
                   per_cycle=[move(1, amino, keto), move(1, kg, glu)], publish_extent=True)


parts: tuple[Component, ...] = (
    AdipateTransfer(enzyme=active, amino=aminoacid, keto=substrate,
                    glu=glutamate, kg=alpha_ketoglutarate),
)
start: dict[Stock, Quantity] = {}
