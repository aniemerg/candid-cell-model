"""Q9NZN8, doi:10.1038/nsmb.2681. Human NOT module structures
support a CNOT2:CNOT3 heterodimer anchored to CNOT1. Model an optional
cytoplasmic cohort where only complete modules join the existing
scaffold supply. Dimerization first is an accounting assumption.
Assume stable anchoring for the pulse, including CAF1 exchange.
Preassembled scaffold remains a separate starting option.

With equal unassembled CNOT1 and CNOT3 vary CNOT2 for CAF1 available
to TOB1 and guide-directed shortening. Free dimer plus cumulative
anchor extent counts matched CNOT2 and CNOT3 commitments. Only the
latter adds scaffold for downstream nuclease assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l04_cnot1 import scaffold
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NotAnchor(Component):
    source = "Assume 1 T anchoring at unit CNOT1 as for guided shortening."
    dimer: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=assembly * dimer * core,
                 per_cycle=[move(1, core, ready), spend(1, dimer)], publish_extent=True)


core, second, third, dimer = (
    cell.stock(cytosol, name, U) for name in
    ("unassembled_cnot1", "available_cnot2", "available_cnot3", "cnot2_cnot3")
)
parts: tuple[Component, ...] = (
    # Borrow 2/(U T) association and 0.5/T release from CNOT1:CAF1.
    CapPartner(cap=second, partner=third, occupied=dimer).named("not23_pair"),
    Access(pool=dimer).named("not23_access"),
    NotAnchor(dimer=dimer, core=core, ready=scaffold),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (core, second, third, dimer)}
