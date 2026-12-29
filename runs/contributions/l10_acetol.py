"""MAR08497 and RHEA:27988. Follow a minor cytosolic C3 branch.

doi:10.1152/physrev.00001.2019 estimates spontaneous methylglyoxal
formation near 0.1% of physiological triose flux. Assume one triose
pool turnover per T and equal first-order loss from GAP and DHAP.
Each event returns Pi. AKR1B1 competes with GSH capture and KCNAB2,
preserving three carbons as acetol and oxidizing one NADPH per turn.
Treat acetol as the shared endpoint. Buffer protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_akr1b1 import enzyme
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_kcnab2 import carbonyl, acetol
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l10_fbp2 import dhap, gap
from runs.contributions.l10_nak import phosphate_c


class AcetolBranch(Component):
    source = (
        "P15121. Assume dilute methylglyoxal, using l02_akr1b1 unit "
        "reduction scale with an assumed 1 U carbonyl midpoint. Apply "
        "glucose competition at 0.68 U, neglect reciprocal effect of "
        "trace methylglyoxal on glucose reduction."
    )
    ketone: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    loss = parameter(0.001 / T, nonnegative=True)
    k = parameter(1 / (U * T), nonnegative=True)
    from_gap = cycle(rate=loss * aldehyde,
                     per_cycle=[move(1, aldehyde, substrate), form(1, pi)], publish_extent=True)
    from_dhap = cycle(rate=loss * ketone,
                      per_cycle=[move(1, ketone, substrate), form(1, pi)], publish_extent=True)
    reduce = cycle(rate=k * reductase * donor * substrate /
                   (substrate + 1 * U * (1 + sugar / (0.68 * U))),
                   per_cycle=[move(1, substrate, product), move(1, donor, spent)],
                   publish_extent=True)


route = AcetolBranch(ketone=dhap, aldehyde=gap, pi=phosphate_c, substrate=carbonyl, product=acetol,
                     reductase=enzyme, sugar=glucose, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
