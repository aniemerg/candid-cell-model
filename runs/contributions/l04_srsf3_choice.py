"""PMID 26876937. HeLa splicing and RNA binding data support
YTHDC1 recruitment of SRSF3 and antagonism of SRSF10. Supply a
representative m6A-positive cassette exon precursor, with no inferred
locus specificity. Keep basal skipping independent of SRSF10.
Represent SRSF10 binding and YTHDC1:SRSF3 capture as competing
commitments. Use a splice-competent SRSF10 pulse outside general
stress repression. Compare added SRSF10 for short messages and
SRSF3 availability. Each held precursor removes one SRSF10 until
skipping releases it. Assume 1 T binding at unit factor and the
same 1 T resolution as inclusion.
Assume the available nuclear SRSF3 fraction used for export can also
participate here. Ligand already methylated, so no second SAM transfer.

Compare inclusion versus skipping at limiting YTHDC1 with and without
the existing minor export pulse. Track SRSF3 available for let-7. One
RNA in each outcome through TAP, with one reader and SRSF3 on the
committed intermediate. Assume stable delivered templates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_clk_srsf3 as sr, l04_adar2 as export
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class MethylatedChoice(Component):
    source = "Assume 1 T unit-partner commitment, 1 T skipping and 1 T resolution as for SRC N1."
    reader: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    included: Stock = reads_amount(U)
    skipped: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    process = parameter(1 / T, nonnegative=True)
    srsf10: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    exclude = cycle(rate=binding * srsf10 * precursor,
                    per_cycle=[move(1, precursor, held), spend(1, srsf10)])
    resolve = cycle(rate=process * held,
                    per_cycle=[move(1, held, skipped), form(1, srsf10)], publish_extent=True)
    commit = cycle(rate=capture * reader * factor * precursor,
                   per_cycle=[move(1, precursor, bound), spend(1, factor), spend(1, reader)])
    include = cycle(rate=process * bound,
                    per_cycle=[move(1, bound, included), form(1, factor), form(1, reader)], publish_extent=True)
    skip = flow(source=precursor, target=skipped, rate=process * precursor)


precursor, bound, included, skipped, first, second = (
    cell.stock(nucleus, "m6a_cassette_" + key, U) for key in
    ("precursor", "ythdc1_srsf3", "included", "skipped", "tap_included", "tap_skipped")
)
srsf10 = cell.stock(nucleus, "available_srsf10", U)
held = cell.stock(nucleus, "m6a_cassette_srsf10", U)
long = cell.stock(cytosol, "m6a_cassette_included_message", U)
short = cell.stock(cytosol, "m6a_cassette_skipped_message", U)
parts: tuple[Component, ...] = (
    Access(pool=sr.reader).named("ythdc1_access"),
    Access(pool=precursor).named("m6a_cassette_access"),
    MethylatedChoice(srsf10=srsf10, held=held,
                     reader=sr.reader, factor=sr.sr.srsf3, precursor=precursor, bound=bound,
                     included=included, skipped=skipped),
    export.HostDelivery(nuclear=included, receptor=sr.tap.pair, loaded=first,
                        message=long).named("m6a_cassette_included_export"),
    export.HostDelivery(nuclear=skipped, receptor=sr.tap.pair, loaded=second,
                        message=short).named("m6a_cassette_skipped_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, bound, included, skipped, first, second, long, short, held, srsf10)}
