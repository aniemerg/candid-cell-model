"""P0DUH7, PMID 19122663. Model inhibitory translation in cis.
A single HR template pulse supports upstream or main starts. At
matched total loading vary upstream capture and compare nuclear
hairless delivery and H3K9me2 turnover. Each commitment returns
one ribosome with one corresponding product. Only the main product
enters the nuclear enzyme pool. No separate trans repression.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l07_hairless import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class HairlessStarts(Component):
    source = (
        "Borrow shared Translation loading and main completion. "
        "Assume equal branch probabilities, no downstream reinitiation "
        "after the upstream product, fourfold faster short completion "
        "and 1 T import. Buffer amino acids, energy and transport factors."
    )
    message: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    main: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    fraction = parameter(0.5, within=(0, 1))
    short = parameter(4 / T, nonnegative=True)
    long = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    _starts = loading * free * message
    divert = flow(source=free, target=upstream, rate=fraction * _starts, publish_total=True)
    initiate = flow(source=free, target=main, rate=(1 - fraction) * _starts, publish_total=True)
    finish_short = cycle(rate=short * upstream, per_cycle=[move(1, upstream, free), form(1, peptide)])
    finish_main = cycle(rate=long * main, per_cycle=[move(1, main, free), form(1, precursor)])
    deliver = flow(source=precursor, target=nuclear, rate=transit * precursor, publish_total=True)


message, inactive, upstream, main, peptide, precursor = (
    cell.stock(cytosol, name, U) for name in (
        "hairless_mrna", "inactive_hairless_mrna", "hrurf_ribosomes", "hairless_ribosomes",
        "hrurf_peptide", "new_hairless",
    )
)
parts: tuple[Component, ...] = (
    HairlessStarts(message=message, free=tr.free, upstream=upstream, main=main,
                   peptide=peptide, precursor=precursor, nuclear=active),
    tr.MessageDecay(message=message, inactive=inactive).named("hairless_decay"),
    degradation(peptide, 0.25 / T, source="Borrow hairless lifetime of 4 T for the short product."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, upstream, main, peptide, precursor)}
