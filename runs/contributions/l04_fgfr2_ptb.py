"""R-HSA-6803523, PMIDs 10982855 and 9858549. Represent joint
PTB and hnRNP A1 repression as commitment to IIIc on the existing
optional precursor. Use an effective pair of bound factors per RNA,
without specifying binding order or a preformed heterodimer. The
earlier unassisted exit represents other basal IIIc selection.
Limit the comparison to already transcribed precursors.

At fixed ESRP1 and PTB tract pulses vary hnRNP A1 for PTBP1 available
to RAVER2 and cytosolic FGFR2 IIIb delivery. Count the intermediate
in both regulators and the RNA inventory. Release both at resolution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_esrp1 as choice
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_raver2 import ptb
from runs.nuclear_inventory import cell, nucleus


class RepressIIIb(Component):
    source = "Match 1 T encounter at unit partners and 1 T commitment delay to ESRP1."
    incoming: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    output_rna: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    commit = cycle(rate=binding * incoming * first * second,
                   per_cycle=[move(1, incoming, held), spend(1, first), spend(1, second)])
    resolve = cycle(rate=processing * held,
                    per_cycle=[move(1, held, output_rna), form(1, first), form(1, second)],
                    publish_extent=True)


a1 = cell.stock(nucleus, "free_hnrnpa1", U)
held = cell.stock(nucleus, "fgfr2_ptbp1_hnrnpa1", U)
parts: tuple[Component, ...] = (
    Access(pool=ptb).named("ptbp1_tract_access"),
    RepressIIIb(incoming=choice.precursor, first=ptb, second=a1, held=held, output_rna=choice.iiic),
)
start: dict[Stock, Quantity] = {a1: 0 * U, held: 0 * U}
