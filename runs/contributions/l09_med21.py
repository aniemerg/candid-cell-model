"""Q13503. PMC5207194 human Mediator assembly and Pol II
association implicate the MED21-MED7 hinge. PDB 7NVR for human
PIC context. Require one folded pair per optional middle-module
precursor. Joining before MED6 is an accounting order only. The
result enters l07_med6 then competes for CDK8/19 or PIC docking.
ACTB and ALDH2 precursor supply depends on existing Pol II loading.
No promoter specificity assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l07_med6 import precursor
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus


class HingePair(InhibitorBinding):
    source = "Assume reversible 1/(U T) association and 0.5/T dissociation before incorporation."


class MiddleCompletion(Component):
    source = "Borrow MED6 2/(U T) assembly. Hinge remains in the core through docking and release."
    hinge: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    assembly = parameter(2 / (U * T), nonnegative=True)
    join = cycle(rate=assembly * hinge * remainder,
                 per_cycle=[move(1, remainder, assembled), spend(1, hinge)], publish_extent=True)


med7, med21, hinge, remainder = (
    cell.stock(nucleus, name, U) for name in (
        "available_med7", "available_med21", "med7_med21_hinge", "mediator_lacking_med6_med7_med21",
    )
)
parts: tuple[Component, ...] = (
    HingePair(inhibitor=med21, partner=med7, bound=hinge).named("med21_med7"),
    Access(pool=hinge).named("med21_hinge_access"),
    MiddleCompletion(hinge=hinge, remainder=remainder, assembled=precursor),
)
# Closed assembly pulse. Pre-existing MED6 precursors already contain the pair.
start: dict[Stock, Quantity] = {s: 0 * U for s in (med7, med21, hinge, remainder)}
