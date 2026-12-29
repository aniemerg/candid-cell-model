"""OPR-P43250-O75581. PMID 19801552 supports direct GRK6 transfer
to LRP6. Restrict the branch to WNT3A-occupied receptor, with other
priming routes competing. Compare CK1 recruitment and Axin retention
across GRK6 inputs at fixed WNT3A. Count one ATP per first mark
and one retained surface complex through subsequent kinase steps.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_lgr6 import engaged
from runs.contributions.l06_cdk14 import primed
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_grk6 import kinase


class Grk6Priming(Component):
    source = (
        "Assume one representative PPPSP motif and rapid membrane "
        "encounters. Borrow ADRB2 0.5/T at unit kinase and ATP. "
        "Assume dilute substrates without GRK6 sequestration."
    )
    enzyme: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    prime = cycle(rate=activity * enzyme * receptor * atp,
                  per_cycle=[move(1, receptor, primed), move(1, atp, adp)], publish_extent=True)


parts: tuple[Component, ...] = (
    Grk6Priming(enzyme=kinase, receptor=engaged, primed=primed, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {}
