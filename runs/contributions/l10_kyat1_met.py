"""At equal ADI1 product compare SNAT1 loading and kynurenate
formation. KYAT1 can now return methionine to MARS1 while NIT2
recovers the glutamine C5 skeleton. The alpha nitrogen enters
methionine, leaving amide nitrogen for ammonium release by NIT2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_afmid import kyat1
from runs.contributions.l02_enoph1 import product
from runs.contributions.l04_elp3 import met
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l10_kyat1 import kgm


class GlutamineMethionineTransfer(Component):
    source = (
        "Human-GEM MAR08607, Q16773 RHEA:30392. Human GTK "
        "specificity PMC2474740. Reuse PLP-loaded sites in l02_afmid. "
        "Assume 0.5/(U² T) dilute coefficient like kynurenine transfer, "
        "with KGM ring closure and hydrolysis limiting backflow."
    )
    sites: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    methionine: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * sites * donor * acceptor,
        per_cycle=[move(1, donor, residual), move(1, acceptor, methionine)], publish_extent=True,
    )


route = GlutamineMethionineTransfer(sites=kyat1, donor=glutamine, acceptor=product, residual=kgm, methionine=met)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
