"""Human-GEM MAR04197 RHEA:10401. Select Q6YP21 on the basis
of KAT III glutamine transaminase activity. PMC4223302 describes
poorer pyruvate acceptance by mouse KAT III. Test weak turnover
by the existing conditional human matrix fraction. NIT2 consumption
supports a forward pulse. No endogenous glutamine influx inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_niaufx import ala
from runs.contributions.l01_nit2 import kgm
from runs.contributions.l03_gls import glutamine
from runs.contributions.l03_kyat3 import active, pyruvate


class MatrixGlutamineTransfer(Component):
    source = (
        "Assume PLP-loaded KYAT3 in dilute regime. Set 0.05/T at "
        "unit pools, a tenth of GPT2 nominal demand to represent "
        "weak pyruvate acceptance. Retain the amide on C5 until NIT2."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    k = parameter(0.05 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=k * enzyme * donor * acceptor,
                     per_cycle=[move(1, donor, keto), move(1, acceptor, amino)], publish_extent=True)


parts: tuple[Component, ...] = (
    MatrixGlutamineTransfer(enzyme=active, donor=glutamine, acceptor=pyruvate, keto=kgm, amino=ala),
)
# Vary GLS at equal matrix glutamine pulse. Each transfer produces
# one alanine plus one total oxoglutaramate for open-chain hydrolysis.
start: dict[Stock, Quantity] = {}
