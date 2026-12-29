"""MAR03809 RHEA:19516. Reuse the P00480 trimer, forward
reaction and turnover from l03_cps1. PMC7818446 reports an
approximately 10^5 equilibrium preference for citrulline plus Pi.
Borrow the chemical ratio from that nonhuman enzyme context,
assuming buffered protons and a common effective volume. No
claim about reverse flux in an intact liver.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_cps1 import otc, citrulline, phosphate, carbamoyl, ornithine
from runs.contributions.l09_turnover import Access


class MatrixPhosphorolysis(Component):
    source = (
        "Scale the illustrative 1/(U² T) forward coefficient by "
        "1e-5 in reverse. Dilute limit before shared substrate caps."
    )
    trimer: Stock = reads_amount(U)
    cit: Stock = reads_amount(U)
    orn: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    carbamoyl: Stock = reads_amount(U)
    k = parameter(1e-5 / (U * U * T), nonnegative=True)
    recover = cycle(rate=k * trimer * cit * pi,
                    per_cycle=[move(1, cit, orn), move(1, pi, carbamoyl)], publish_extent=True)


route = MatrixPhosphorolysis(trimer=otc, cit=citrulline, orn=ornithine, pi=phosphate, carbamoyl=carbamoyl)
parts: tuple[Component, ...] = (
    route, Access(pool=citrulline).named("matrix_citrulline_access"),
)
# At fixed ORC2 entry compare Pi supply in the absence of CPS1.
# Reverse OTC competes with ORC1 export and recovers one C5 and
# one phosphorylated C1 from C6 without ATP recovery.
start: dict[Stock, Quantity] = {}
