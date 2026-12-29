"""PMID 37548402. Tpm1 reporter splicing in nuclear extracts
supports RBPMS-mediated exon 3 repression and cooperative contacts
with MBNL1 and RBFOX2. Represent a responsive human smooth-muscle
RNA pulse. Assume one effective multivalent RBPMS assembly and one
of each coregulator per committed RNA. This limiting case does not
establish an obligate heterotrimer. Basal processing includes exon 3.
Both alternatives reach TAP, separate from the cardiac TPM1 chain.

Compare matched nuclear RBPMS and RBFOX2 with and without MBNL1
for exon 3 inclusion and available RBFOX2. Count all three regulators
in held and one TAP pair in each loaded RNA. Release each regulator
on resolution, without inferring alternative protein function.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_adar2 as export, l04_rbfox2 as fox, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Tpm1Selection(Component):
    source = "Borrow 1 T unit-factor encounter, resolution and competing basal delays from FGFR2."
    mbnl: Stock = reads_amount(U)
    rbpms: Stock = reads_amount(U)
    fox: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    included: Stock = reads_amount(U)
    skipped: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    basal = flow(source=precursor, target=included, rate=processing * precursor)
    commit = cycle(rate=capture * mbnl * rbpms * fox * precursor,
                   per_cycle=[move(1, precursor, held), spend(1, mbnl), spend(1, rbpms), spend(1, fox)])
    skip = cycle(rate=processing * held,
                 per_cycle=[move(1, held, skipped), form(1, mbnl), form(1, rbpms), form(1, fox)],
                 publish_extent=True)


mbnl, rbpms, precursor, held, included, skipped = (
    cell.stock(nucleus, name, U) for name in (
        "available_mbnl1", "nuclear_rbpms_oligomer", "smooth_tpm1_pre", "tpm1_rbpms_mbnl1_rbfox2",
        "tpm1_ex3_included", "tpm1_ex3_skipped",
    )
)
targets = {
    name: (rna, cell.stock(nucleus, "tap_tpm1_" + name, U),
           cell.stock(cytosol, "tpm1_message_" + name, U),
           cell.stock(cytosol, "tpm1_inactive_" + name, U))
    for name, rna in (("ex3", included), ("skip3", skipped))
}
parts: tuple[Component, ...] = (
    Access(pool=precursor).named("tpm1_choice_access"),
    Tpm1Selection(mbnl=mbnl, rbpms=rbpms, fox=fox.free, precursor=precursor, held=held,
                  included=included, skipped=skipped),
    *(part for name, (rna, loaded, message, inactive) in targets.items() for part in (
        export.HostDelivery(nuclear=rna, receptor=export.tap.pair, loaded=loaded,
                            message=message).named("tpm1_export_" + name),
        tr.MessageDecay(message=message, inactive=inactive).named("tpm1_decay_" + name),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mbnl, rbpms, precursor, held)}
start.update({s: 0 * U for pools in targets.values() for s in pools})
