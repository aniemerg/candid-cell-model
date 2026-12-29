"""Q9NNW7 RHEA:20345 in the NADPH-consuming direction.

JBC S0021925819762371, mitochondrial Prx3 can be reduced by both
Trx2 and Grx2. Follow intersubunit PRDX3 disulfide equivalents,
separate from the intraprotein pulse of l02_glrx2. Both routes
consume one electron pair per disulfide. GSH recycling via GSR and
TXNRD2 compete with P5CS for matrix NADPH. Finite closed TXN2 and
PRDX3 cohorts over a peroxide pulse. Water and protons buffered.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions import l02_glrx2 as grx
from runs.contributions.l03_p5cs import nadph, nadp
from runs.contributions.l05_txnrd1 import ThioredoxinReduction
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixThioredoxin(ThioredoxinReduction):
    source = (
        "Q9NNW7. Borrow cytosolic transfer law at 1/(U² T) for the "
        "active mitochondrial TXNRD2 dimer. Retain bound flavin."
    )


class Prdx3Exchange(Component):
    source = (
        "Assume matched reduction hazards of 0.5/T at unit reducing "
        "partners, borrowing GLRX2 scale. Use one peroxide per "
        "disulfide formed at 1/(U T). Omit overoxidation."
    )
    peroxide: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    attack = parameter(1 / (U * T), nonnegative=True)
    repair = parameter(0.5 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(spent, capacity=limit * spent, grant=proportional)
    oxidize = cycle(rate=attack * active * peroxide,
                    per_cycle=[move(1, active, spent), spend(1, peroxide)], publish_extent=True)
    recover = cycle(rate=repair * spent * reduced,
                    per_cycle=[move(1, spent, active), move(1, reduced, oxidized)], publish_extent=True)


active, reduced, oxidized, prx, bridge, peroxide = (
    cell.stock(matrix, name, U) for name in (
        "active_txnrd2", "txn2_reduced", "txn2_oxidized", "prdx3_ready",
        "prdx3_disulfide", "hydrogen_peroxide",
    )
)
parts: tuple[Component, ...] = (
    MatrixThioredoxin(enzyme=active, reduced=reduced, oxidized=oxidized, nadph=nadph, nadp=nadp),
    Prdx3Exchange(peroxide=peroxide, active=prx, spent=bridge, reduced=reduced, oxidized=oxidized),
    grx.MatrixRepair(active=grx.enzyme, reduced=grx.reduced, oxidized=grx.oxidized,
                     damaged=bridge, repaired=prx).named("glrx2_prdx3"),
    synthesis(active, 0.1 * U / T, source="Assume steady matrix maturation at 1 U."),
    degradation(active, 0.1 / T, source="Borrow GLRX2 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, reduced: 0.25 * U, oxidized: 0 * U,
    prx: 0.25 * U, bridge: 0 * U, peroxide: 0 * U,
}
