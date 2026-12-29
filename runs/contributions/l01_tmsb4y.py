"""Compare a supplied TMSB4Y cohort with none at equal ACTB input.

Bound ACTB leaves the pool feeding basal and branch growth. Include complex
once in total ACTB and once in total TMSB4Y. Expression is unspecified.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class ThymosinBuffer(Component):
    source = (
        "O14604 row 893798 IBA, UniProt TMSB4Y sequestration by similarity. "
        "PMID 1627561 measured conventional thymosin beta4, platelet actin "
        "Kd 0.4-0.7 micromolar and 1:1 binding. Borrow stoichiometry only. "
        "Assume reversible capture on the growth timescale, 1/T at 1 U "
        "free binder and half occupancy at 0.5 U free monomer in isolation. "
        "No measured Y-specific affinity or molar conversion."
    )
    monomer: Stock = reads_amount(U)
    binder: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    sequester = cycle(rate=capture * monomer * binder,
                      per_cycle=[spend(1, monomer), spend(1, binder), form(1, complex_pool)])
    release = cycle(rate=escape * complex_pool,
                    per_cycle=[spend(1, complex_pool), form(1, binder), form(1, monomer)])


free = cell.stock(cytosol, "tmsb4y_available", U)
bound = cell.stock(cytosol, "tmsb4y_actb", U)
buffer = ThymosinBuffer(monomer=actb_protein, binder=free, complex_pool=bound)
parts: tuple[Component, ...] = (buffer,)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
