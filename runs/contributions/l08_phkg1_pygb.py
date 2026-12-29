"""OPM-Q16816-P11216. PMC5000057 Fig 1e compares phosphorylated
human brain phosphorylase with and without AMP. Assign transfer to
PHKG1 within the competent holoenzyme as a conditional isoform
choice. Use Ser14 numbering from that assay. Lump the two marks
per PLP-loaded dimer. Short pulse before phosphatase reversal.

At equal PYGB supply compare glycogen loss and PGM1 substrate
with or without active kinase at low AMP. Each marked dimer costs
two ATP. Count retired dimers separately from glycogen turnover.
One terminal residue and one free phosphate give one G1P.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l10_pygb as brain
from runs.contributions.l10_phkg1 import active, adp_c, atp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class BrainPhosphorylation(Component):
    source = (
        "Borrow l10_phkg1 ATP midpoint 2 U and halve transfer rate for "
        "two successive marks. Assume phosphorylated activity reaches "
        "25% of maximum without AMP, approaching the same plateau as "
        "unmarked enzyme with AMP. Use l10_pygb 1 U signal midpoint."
    )
    kinase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    residues: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    residual = parameter(0.25, within=(0, 1))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(
        rate=transfer * kinase * resting * donor / (2 * U + donor),
        per_cycle=[move(1, resting, marked), move(2, donor, spent)], publish_extent=True,
    )
    _fraction = residual + (1 - residual) * signal / (signal + 1 * U)
    shorten = cycle(
        rate=activity * marked * _fraction * residues * pi,
        per_cycle=[spend(1, residues), spend(1, pi), form(1, product)], publish_extent=True,
    )


marked = cell.stock(cytosol, "brain_pygb_a_dimer", U)
parts: tuple[Component, ...] = (
    BrainPhosphorylation(kinase=active, resting=brain.active, marked=marked, donor=atp_c,
                         spent=adp_c, signal=brain.amp, residues=brain.glycogen,
                         pi=brain.phosphate_c, product=brain.g1p),
    Access(pool=brain.active).named("pygb_b_dimer_access"),
    degradation(marked, 0.05 / T, source="Keep the PYGB b 20 T residence."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
