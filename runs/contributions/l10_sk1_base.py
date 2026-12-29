"""At matched KDSR flux compare acylation, ATP consumption and
SGPP1 return before and after SK1 tagging. Count the sphingoid base
in ER sphinganine, sphinganine phosphate and downstream products.
No free equilibration of ER and general cytosolic bases is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_kdsr import base
from runs.contributions.l06_sphk2 import phosphate
from runs.contributions.l09_sphingosine import sk1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c


class NascentBasePhosphorylation(Component):
    source = (
        "MAR00741 product of KDSR. PMC2918438 shows cytosolic and "
        "ER-associated SK1 access to newly synthesized dihydrosphingosine. "
        "Reuse untagged kinase and borrow l09_sphingosine dilute rate "
        "with an assumed half-access factor at the ER, buffered Mg and H+."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * kinase * substrate * atp,
        per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True,
    )


route = NascentBasePhosphorylation(kinase=sk1, substrate=base, product=phosphate, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route, Access(pool=base).named("er_sphinganine_access"))
start: dict[Stock, Quantity] = {}
