"""MAR03868 and RHEA:75701. Alternative donor for FAD-loaded GSR.

Use the free cytosolic disulfide competing with GLO1 modification.
Each NADH spent yields one NAD+ for GAPDH and two GSH for glyoxalase
or GLRX2 import. Keep matrix redox separate. No additional enzyme.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import nadph
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import cyt_gsr, gssg
from runs.contributions.l06_ldh4 import nad, nadh


class AlternativeReduction(Component):
    source = (
        "doi:10.1016/0005-2744(69)90281-2, human erythrocyte NAD(P)H "
        "kinetics. Borrow l06_gsr midpoint 0.4 U for GSSG. Restrict "
        "NADH to capacity left by NADPH at default 0.1 U midpoint, "
        "neglect displacement of NADPH. Assume tenfold higher NADH "
        "midpoint and tenfold slower turnover as a minor branch. "
        "Buffer H+ and omit high-substrate inhibition."
    )
    enzyme: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    preferred: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    _free = enzyme * (0.1 * U) / (preferred + 0.1 * U)
    recover = cycle(rate=turnover * _free * oxidized / (oxidized + 0.4 * U)
                    * donor / (donor + 1 * U),
                    per_cycle=[spend(1, oxidized), form(2, reduced), move(1, donor, spent)],
                    publish_extent=True)


reaction = AlternativeReduction(enzyme=cyt_gsr, oxidized=gssg, reduced=gsh,
                                preferred=nadph, donor=nadh, spent=nad)
parts: tuple[Component, ...] = (reaction,)
start: dict[Stock, Quantity] = {}
