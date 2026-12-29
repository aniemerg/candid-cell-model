"""Mitochondrial RNA recycling, Reactome R-HSA-9836822.

Take a finite four-nucleotide cohort with one of each base on average
and a 5-prime monophosphate. Track the final dinucleotide separately:
PMIDs 31588022 and 32365187 support preferential terminal dimer
cleavage by human REXO2. Assume no positional bias in composition.
Represent a pair of identical-composition populations in mean units,
using one U of intermediates per RNA molecule. Released CMP can drive
SLC25A36 counterexchange. Whole-message ledgers have unknown residual
lengths and are excluded from this defined fragment input.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_rars2 import amp
from runs.contributions.l03_slc25a36 import cmp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ShortRnaRecovery(Component):
    source = (
        "UniProt Q9Y3B8. Pool first two hydrolyses. Borrow one T per "
        "terminal dimer at unit enzyme from matrix RNA processing, "
        "allow four T for the longer substrate to reflect two slower "
        "cuts. Water and metal cofactor buffered. Count two complete "
        "substrate molecules per extent so each stage releases one "
        "of each nucleotide on average. No substrate pairing required."
    )
    enzyme: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    trim = parameter(0.25 / (U * T), nonnegative=True)
    finish = parameter(1 / (U * T), nonnegative=True)
    shorten = cycle(
        rate=trim * enzyme * four * 0.5,
        per_cycle=[spend(2, four), form(2, two), form(1, amp), form(1, cmp),
                   form(1, gmp), form(1, ump)], publish_extent=True,
    )
    split = cycle(
        rate=finish * enzyme * two * 0.5,
        per_cycle=[spend(2, two), form(1, amp), form(1, cmp), form(1, gmp), form(1, ump)],
        publish_extent=True,
    )


enzyme, four, two, gmp, ump = (
    cell.stock(matrix, name, U) for name in (
        "active_rexo2", "four_nt_rna", "two_nt_rna", "gmp", "ump",
    )
)
recovery = ShortRnaRecovery(enzyme=enzyme, four=four, two=two, amp=amp, cmp=cmp_m, gmp=gmp, ump=ump)
parts: tuple[Component, ...] = (
    recovery,
    synthesis(enzyme, 0.05 * U / T, source="Balance unit matrix delivery and dimer assembly."),
    degradation(enzyme, 0.05 / T, source="Borrow 20 T lifetime from matrix degradosome."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, four: 0 * U, two: 0 * U, gmp: 0 * U, ump: 0 * U}
