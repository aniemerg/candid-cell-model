"""PMID 20176811, native human HeLa Prp19/CDC5L complexes.
Model stable core incorporation of PRL1 (PLRG1) followed by allocation
of peripheral AD002 (CWC15). No direct PRL1:AD002 contact assumed.
Use four PRPF19 and one each CDC5L, BCAS2, PLRG1 and CWC15 per
competent unit. Choose one CDC5L given uncertain copy number.
CTNNBL1 and HSPA8 permissive. Assembly order is bookkeeping.

Treat priming.tetramer as a fully allotted unit including its existing
preassembled start. Add only separate free subunit pulses. Assume
rapid partner reassociation after ILS disassembly, counting the set
throughout the cycle even if peripheral components transiently leave.
Compare PLRG1 supply at matched CWC15 and limiting initial complete
units for B-act-IV formation and available DHX16. Closed subunit pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_priming import tetramer
from runs.nuclear_inventory import cell, nucleus


class Prp19Core(Component):
    source = (
        "Borrow 1 T encounter times at unit partners from nuclear assembly. "
        "Treat the partial scaffold as a matched inventory and peripheral "
        "allocation as stable over the priming interval."
    )
    scaffold: Stock = reads_amount(U)
    plrg1: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    cwc15: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    incorporate = cycle(rate=encounter * scaffold * plrg1,
                        per_cycle=[move(1, scaffold, core), spend(1, plrg1)])
    allocate = cycle(rate=encounter * core * cwc15,
                     per_cycle=[move(1, core, ready), spend(1, cwc15)], publish_extent=True)


scaffold, plrg1, core, cwc15 = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "prpf19_tetramer_cdc5l_bcas2_sets", "free_plrg1", "prpf19_cdc5l_bcas2_plrg1", "free_cwc15",
    )
)
parts: tuple[Component, ...] = (
    Prp19Core(scaffold=scaffold, plrg1=plrg1, core=core, cwc15=cwc15, ready=tetramer),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
