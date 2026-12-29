"""MAR10462 RHEA:82888. PMC2254172 measured human liver and
recombinant SULT1A1*2 indoxyl sulfation. Restrict to low indoxyl
without substrate inhibition. Use an optional cytosolic pulse.
Assume 1/(U T) capture and 1/T escape at 1 micromolar/U. Borrow
PAPS half saturation 0.65 U and turnover 1/T from iodothyronines.
Only free sites accept indoxyl or undergo loss. Bound enzyme becomes
unavailable for T3/T2 until release. PAPSS supplies the donor and
BPNT1 sees one PAP per sulfate. Protons buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l10_sult1a1 import active, pap, paps
from runs.contributions.l09_turnover import Access


class IndoxylSulfation(Component):
    source = __doc__
    indoxyl: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pap: Stock = reads_amount(U)
    paps: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=bind * active * indoxyl,
                    per_cycle=[spend(1, active), spend(1, indoxyl), form(1, held)])
    release = cycle(rate=off * held,
                    per_cycle=[spend(1, held), form(1, active), form(1, indoxyl)])
    transfer = cycle(rate=turnover * held * paps / (0.65 * U + paps),
                     per_cycle=[spend(1, held), spend(1, paps), form(1, active),
                                form(1, sulfate), form(1, pap)], publish_extent=True)


indoxyl = cell.stock(cytosol, "indoxyl", U)
held = cell.stock(cytosol, "sult1a1_indoxyl", U)
sulfate = cell.stock(cytosol, "indoxyl_sulfate", U)
reaction = IndoxylSulfation(
    indoxyl=indoxyl,
    held=held,
    sulfate=sulfate,
    active=active,
    pap=pap,
    paps=paps,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=active).named("free_sult1a1_access"),
    Access(pool=held).named("sult1a1_indoxyl_access"),
)
start: dict[Stock, Quantity] = {
    indoxyl: 0 * U,
    held: 0 * U,
    sulfate: 0 * U,
}
