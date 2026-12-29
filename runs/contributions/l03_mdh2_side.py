"""Human-GEM MAR20205, P40926 RHEA:57174. Use the L isomer.
PMID 17603759 found purified mitochondrial MDH reduced oxoglutarate
with about 10^7 times lower efficiency than oxaloacetate. Borrow
that relative specificity for matrix MDH2 under dilute conditions.
Use the existing OAA coefficient and assume comparable U scales.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_mdh2 import active, nad, nadh
from runs.contributions.l03_l2hgdh import substrate, alpha_ketoglutarate


class MinorMDHReduction(Component):
    source = (
        "Assume fixed pH, dilute substrates, and identical NADH dependence "
        "for both acceptors. Neglect displacement at this trace activity."
    )
    enzyme: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.5e-7 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=activity * enzyme * keto * donor,
                   per_cycle=[move(1, keto, acid), move(1, donor, spent)], publish_extent=True)


# Complete repair restores C5. Under the existing L2HGDH acceptor
# assumption each round reduces one Q at the expense of one NADH.
parts: tuple[Component, ...] = (
    MinorMDHReduction(enzyme=active, keto=alpha_ketoglutarate, acid=substrate,
                      donor=nadh, spent=nad),
)
start: dict[Stock, Quantity] = {}
