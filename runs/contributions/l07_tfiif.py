"""TFIIF competence limits the upstream supply of PIC scaffolds.

P35269 IDA 246639 and IPI 246749 connect GTF2F1 to initiation and
TFIIF membership. PMID 9762906 studies the human RAP74:RAP30 complex
in the PIC. Use one GTF2F1 per effective GTF2F2-containing partial set.
Assume the completed initiation capacity persists through Mediator
exchange. This coarse-grains factor reuse, without fixing the molecular
order of DNA, polymerase and Mediator binding.

The original available and docked scaffolds count as already competent.
Move 1 U from l04_mediator_pic.scaffold to partial and compare 0.2 and
1 U available GTF2F1. Follow docked Mediator and the two precursor
transcription totals. The scaffold balance includes partial, available
and docked. The same Pol II pool still supplies all initiation flux.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_mediator_pic import scaffold
from runs.nuclear_inventory import cell, nucleus


class TfiifCompletion(Component):
    source = (
        "P35269. Closed structural cohorts over 4 T. Assume irreversible "
        "completion on the 1 T unit-input scale used for TFIIIB loading."
    )
    alpha: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=association * alpha * incomplete,
        per_cycle=[spend(1, alpha), spend(1, incomplete), form(1, competent)],
        publish_extent=True,
    )


gtf2f1 = cell.stock(nucleus, "available_gtf2f1", U)
partial = cell.stock(nucleus, "pic_scaffolds_missing_gtf2f1", U)
start: dict[Stock, Quantity] = {gtf2f1: 0 * U, partial: 0 * U}
completion = TfiifCompletion(alpha=gtf2f1, incomplete=partial, competent=scaffold)
parts: tuple[Component, ...] = (completion,)
