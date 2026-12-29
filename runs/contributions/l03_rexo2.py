"""Mitochondrial RNA recycling, Reactome R-HSA-9836822.

Take a finite four-nucleotide cohort with one of each base on average
and a 5-prime monophosphate. Track the final dinucleotide separately:
PMIDs 31588022 and 32365187 support preferential terminal dimer
cleavage by human REXO2. Assume no positional bias in composition.
Represent a pair of identical-composition populations in mean units,
using one U of intermediates per RNA molecule. Released CMP can drive
SLC25A36 counterexchange. Whole-message ledgers have unknown residual
lengths and are excluded from this defined fragment input.

R-HSA-9836828 counts the matrix enzyme as a homotetramer (gel
filtration, PMID 23741365). Crystal structures show a dimer whose
two active sites are each completed by the partner chain (PMID
31588022), so no free chain is active. Count active_rexo2 as one
assembled tetramer, a pair of such dimers, built from four chains
of one matrix subunit pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_rars2 import amp
from runs.contributions.l03_slc25a36 import cmp_m
from runs.contributions.l09_turnover import Access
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


class TetramerAssembly(Component):
    source = (
        "PMID 23741365 tetramer and PMID 31588022 shared active sites. "
        "Collapse dimer formation and dimer pairing into one step that "
        "is second order in free chains, the slower of two encounters. "
        "Assume 1/(U T) joining and no dissociation of the obligate "
        "oligomer; neither is measured. Assembled units leave only by "
        "turnover. Each unit keeps the rates earlier assigned to one "
        "U of enzyme, so four sites share that turnover."
    )
    subunit: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    join = cycle(
        rate=joining * subunit * subunit,
        per_cycle=[spend(4, subunit), form(1, assembled)], publish_extent=True,
    )


enzyme, four, two, gmp, ump = (
    cell.stock(matrix, name, U) for name in (
        "active_rexo2", "four_nt_rna", "two_nt_rna", "gmp", "ump",
    )
)
subunit = cell.stock(matrix, "free_mature_rexo2", U)
recovery = ShortRnaRecovery(enzyme=enzyme, four=four, two=two, amp=amp, cmp=cmp_m, gmp=gmp, ump=ump)
assembly = TetramerAssembly(subunit=subunit, assembled=enzyme).named("l03_rexo2_tetramer_assembly")
parts: tuple[Component, ...] = (
    recovery,
    assembly,
    Access(pool=subunit).named("free_mature_rexo2_access"),
    synthesis(
        subunit, 0.2112 * U / T,
        source=(
            "Effective matrix delivery of mature chains. Balances 1 U of "
            "tetramer: four chains per unit at 0.05/T, plus 0.05/T loss "
            "of the 0.2236 U free pool."
        ),
    ),
    degradation(subunit, 0.05 / T, source="Assume free chains share the assembled lifetime."),
    degradation(
        enzyme, 0.05 / T,
        source="Borrow 20 T lifetime from matrix degradosome. No REXO2 row in the hepatocyte tables.",
    ),
)
# Free chains rest where joining 1 * 0.2236**2 equals tetramer loss 0.05 U/T.
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, subunit: 0.2236 * U, four: 0 * U, two: 0 * U, gmp: 0 * U, ump: 0 * U,
}
