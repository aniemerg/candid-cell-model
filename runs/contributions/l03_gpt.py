"""P24298 RHEA:19453 PMID 11863375. Complement the forward
ALT1 reaction of l02_pnpo with the reverse limb. Only cytosolic
PLP-loaded sites participate. Apo sites and PNPO remain unchanged.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_pnpo import alanine, glutamate, holo, keto, pyruvate


class AlanineRegeneration(Component):
    source = (
        "EC 2.6.1.2. Assume dilute substrates and equal coefficients "
        "for both directions, giving zero net turnover at equal "
        "substrate and product activity products. The PLP/PMP cycle "
        "is fast, returning one cofactor per amino group moved."
    )
    enzyme: Stock = reads_amount(U)
    pyr: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    ala: Stock = reads_amount(U)
    oxo: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    regenerate = cycle(
        rate=activity * enzyme * pyr * glu,
        per_cycle=[move(1, pyr, ala), move(1, glu, oxo)], publish_extent=True,
    )


route = AlanineRegeneration(enzyme=holo, pyr=pyruvate, glu=glutamate, ala=alanine, oxo=keto)
# Compare LAT2 access after PNPO loading vs the apo cohort at fixed
# pyruvate and glutamate. Gross reverse flux restores one C3 amino
# acid and one C5 ketoacid. Subtract forward transfers for net gain.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
