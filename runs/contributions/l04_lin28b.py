"""Partition the existing pri-let-7 supply between retention and cropping.

Q6ZN17 GO:2000635 IDA 498245. PMID 22118463 supports sequestration
of primary transcripts by nuclear LIN28B in human cells. Represent
that context only. PMC11100773 supports Microprocessor recognition of
pri-let-7. Count one active complex as a unit and one hairpin per
transcript. Pool both flanks as one discarded set. Fold export into
cropping with implicit transport capacity, water and cofactors.

Compare 0 and 1 U competent nuclear LIN28B over the first few T at
matched transcription. Follow Dicer substrate and duplex appearance.
Free plus retained LIN28B is fixed. Each Pol II completion contributes
one hairpin across primary, retained, precursor, Dicer-bound and duplex
states. Reversible retention can delay output without reducing long-run
throughput. No inference about silencing competence of the duplex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_dicer as dicer
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearLet7(Component):
    source = (
        "Q6ZN17. Assume capture and cropping compete at equal unit "
        "inputs with a combined 2/T ceiling like Dicer. Assume 2 T "
        "residence in the retained state, twice the unit cropping delay."
    )
    primary: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    lin28b: Stock = reads_amount(U)
    processor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    flanks: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(primary, capacity=ceiling * primary, grant=proportional)
    retain = cycle(
        rate=capture * primary * lin28b,
        per_cycle=[spend(1, primary), spend(1, lin28b), form(1, retained)],
    )
    recover = cycle(
        rate=release * retained,
        per_cycle=[spend(1, retained), form(1, primary), form(1, lin28b)],
    )
    crop = cycle(
        rate=activity * primary * processor,
        per_cycle=[spend(1, primary), form(1, precursor), form(1, flanks)],
        publish_extent=True,
    )


lin28b = cell.stock(nucleus, "available_lin28b", U)
retained = cell.stock(nucleus, "lin28b_pri_let7", U)
processor = cell.stock(nucleus, "active_microprocessor", U)
flanks = cell.stock(nucleus, "let7_flank_sets", U)
partition = NuclearLet7(primary=dicer.primary, retained=retained, lin28b=lin28b,
                        processor=processor, precursor=dicer.precursor, flanks=flanks)
parts: tuple[Component, ...] = (
    partition,
    synthesis(processor, 0.1 * U / T, source="Effective production and assembly of active Microprocessor."),
    degradation(processor, 0.1 / T, source="Borrow illustrative 10 T Dicer renewal time."),
)
# No added nuclear LIN28B cohort in the default context.
start: dict[Stock, Quantity] = {lin28b: 0 * U, retained: 0 * U, processor: 1 * U, flanks: 0 * U}
