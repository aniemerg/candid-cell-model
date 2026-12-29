"""IPA-P62753-Q96RG2. PASK substrate phosphorylation in vitro (PMID
21418524) falls with phosphoinositides. Use accessible PI(4,5)P2
as one inhibitory lipid in rapid equilibrium with kinase, neglecting
depletion at low PASK. Restrict this extrapolation to RPS6 transfer.
Assume access to ribosome-bound substrate and pool one marked site
with S6K2 by function, without identifying the site. Compare marked
40S joining across lipid inputs at matched PASK. Each mark retains
one phosphate and converts one ATP to ADP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l05_pask import active
from runs.contributions.l05_processome import mature
from runs.contributions.l06_pask_state import basal
from runs.contributions.l06_s6k2_rps6 import marked
from runs.contributions.l10_exchange import atp_c, adp_c


class PaskS6Transfer(Component):
    source = (
        "Borrow 0.4/T transfer at unit ATP and active PASK from GYS1 "
        "and half activity for basal PASK. Assume half inhibition at "
        "1 U accessible lipid, folding membrane proximity into midpoint."
    )
    active: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(0.4 / (U * U * T), nonnegative=True)
    residual = parameter(0.5, within=(0, 1))
    sensitivity = parameter(1 / U, nonnegative=True)
    _available = (active + residual * basal) / (1 + sensitivity * lipid)
    mark = cycle(rate=transfer * _available * small * atp,
                 per_cycle=[move(1, small, marked), move(1, atp, adp)], publish_extent=True)


parts: tuple[Component, ...] = (
    PaskS6Transfer(active=active, basal=basal, lipid=pip2, small=mature,
                   marked=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {}
