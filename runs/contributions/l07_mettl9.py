"""An optional preassembly NDUFB3 pulse competes for mitochondrial SAM.

Q9H1A3 RHEA:67076 and PMID 33563959 support NDUFB3 methylation.
Track one representative N1-histidine transfer on imported NDUFB3.
Assume matrix accessibility before incorporation. The reported
respiratory phenotype does not determine a subunit-specific flux ratio.
Both forms therefore enter the common complex I partner stock at equal
rates. Track their recruitment separately until that point.

Move 0.5 U from l10_complex_i.partners to matched incomplete sets
and unmodified NDUFB3. Compare equal matrix donor with 0 and 0.5 U
METTL9. One SAM per methylated subunit becomes SAH, reducing availability
for METTL8. Methylation extent equals free modified plus cumulative
modified incorporation. The original partner supply remains preassembled.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_complex_i import partners
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class HistidineTransfer(Component):
    source = (
        "PMID 37398635 Fig 4B, 15.11 µM Km for a SLC39A7 peptide. "
        "Do not transfer that value to mitochondrial NDUFB3. Assume "
        "1 U half-scales for both substrates and one turnover per T "
        "as an illustrative saturating alternative. Protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    transfer = cycle(
        rate=capacity * enzyme * bare / (bare + 1 * U) * donor / (donor + 1 * U),
        per_cycle=[move(1, bare, methyl), move(1, donor, spent)], publish_extent=True,
    )


class B3Completion(Component):
    source = "PMID 33563959. Borrow NDUFA8 assembly scale with one B3 per functional set."
    subunit: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(0.2 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=association * subunit * partial,
        per_cycle=[spend(1, subunit), spend(1, partial), form(1, complete)], publish_extent=True,
    )


enzyme = cell.stock(matrix, "mitochondrial_mettl9", U)
bare = cell.stock(matrix, "ndufb3_unmodified", U)
methyl = cell.stock(matrix, "ndufb3_n1_methylhistidine", U)
partial = cell.stock(matrix, "complex_i_partners_missing_b3", U)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (enzyme, bare, methyl, partial)}
writer = HistidineTransfer(enzyme=enzyme, bare=bare, methyl=methyl, donor=sam, spent=sah)
parts: tuple[Component, ...] = (
    writer, RemodelerAccess(pool=bare).named("ndufb3_access"),
    RemodelerAccess(pool=partial).named("complex_i_b3_access"),
    B3Completion(subunit=bare, partial=partial, complete=partners).named("bare_b3_completion"),
    B3Completion(subunit=methyl, partial=partial, complete=partners).named("methyl_b3_completion"),
    pt.synthesis(enzyme, 0 * U / T, source="Optional mitochondrial METTL9 supply."),
    pt.degradation(enzyme, 0.1 / T, source="Borrow 10 T mature matrix protein lifetime."),
)
